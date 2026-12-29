"""Compare fresh private outputs to frozen tables. Only aggregate controls and derived R9 forecasts leave work."""
from pathlib import Path
from statistics import fmean
from fractions import Fraction
import csv,io,sys,json,zipfile,math,re,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay import check,sha,manifest

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def equal(x,y,tol=1e-11):
    check(abs(float(x)-float(y))<tol,(x,y))

def exact_key(text):
    s=text.replace(' ','')
    parts=re.findall(r'([A-Z][a-z]?)([0-9.]+)',s)
    check(''.join(e+a for e,a in parts)==s and len(parts)==len(set(e for e,a in parts)),'composition')
    ratios={e:Fraction(a) for e,a in parts}
    check(min(ratios.values())>0,'ratio')
    return '-'.join(sorted(ratios))+'|'+'|'.join(str(ratios[k]/sum(ratios.values())) for k in sorted(ratios))

def collect(lit,work,root,out,verify):
    base=lit/'runs/R9/lit01';later=lit/'runs/R9/lit03'
    targets={'lit01':base,'lit03':later,'assets':lit}
    manifests={name:manifest(path/('assets.sha256' if name=='assets' else 'manifest.sha256')) for name,path in targets.items()}
    identity=[]
    for path in sorted(work.glob('M*/*')):
        group=path.parent.name
        if group=='M11':stage='lit03';name='methods/m11/'+path.name
        elif path.name=='M05_overlap.csv':stage='assets';name='assets/extra/'+path.name
        else:stage='lit01';name=path.name
        digest=sha(path)
        check(digest==manifests[stage][name]==sha(targets[stage]/name),(group,name))
        identity.append(dict(method=group,stage=stage,table=name,sha256=digest,identical=True))
    check(len(identity)==24,'files')
    labels=read(root/'results/labels.csv')
    all_ids={r['obs_id'] for r in labels}
    lookup={r['key']:r for r in labels}
    check(len(lookup)==len(all_ids)==120,'R9')
    data={(r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv') if r['variant']=='diagnostic'}
    extra=[];evidence=[];support=[];stopping=[]
    def log(m,task,n,v):
        evidence.append(dict(method=m,metric=task,n=n,value=v))
    def tab(m,n):return read(work/m/(n+'.csv'))
    # Independent normalized rational comparison across the full Gong table, no tolerance window.
    with zipfile.ZipFile(lit/'assets/extra/Gong.zip') as z:
        names=[k for k in z.namelist() if k.endswith('/features_trainset_all.csv')]
        check(len(names)==1,'Gong input')
        raw=list(csv.DictReader(io.StringIO(z.read(names[0]).decode('utf-8-sig'))))
    hits={}
    for j,r in enumerate(raw):
        k=exact_key(r['composition'])
        if k not in lookup:continue
        t=lookup[k];hits[j]=t['obs_id']
        support.append(dict(obs_id=t['obs_id'],system=t['system'],diameter_agrees=float(t['low'])==float(r['D_max'])))
    ref={int(r['source_index']):r['obs_id'] for r in tab('M09','M09_overlap') if r['obs_id']}
    check(hits==ref and len(raw)==6398 and len(hits)==len(set(hits.values())),'Gong matches')
    log('M09','exact_nominals',len(raw),len(hits))
    log('M09','matching_target',len(hits),sum(t['diameter_agrees'] for t in support))
    for r in tab('M09','M09_LaAlC'):
        source,settings=r['training_file'][-1],r['hyperparameters'][-1]
        weights=[.45,0,.86,.75] if settings=='4' else [.44,0,.60,.72]
        alg=[float(r[k+'_mm']) for k in ('SVR','RF','XGB','LGBM')]
        equal(sum(x*y for x,y in zip(alg,weights))/sum(weights),r['pred_mm'])
        extra.append(dict(model='M09_'+source+settings,obs_id=r['obs_id'],prediction=float(r['pred_mm']),n_train=int(r['n_train'])))
    zhou=tab('M05','M05_author_check')
    log('M05','author_ge_zero',len(zhou),sum(r['author_Ge_zero']=='True' for r in zhou))
    log('M05','max_feature_difference',8*len(zhou),max(abs(float(r[k])) for r in zhou for k in list(r)[4:]))
    # Recompute validation and test errors from individual predictions.
    val=tab('M10','m10_validation')
    for r in tab('M10','m10_checks'):
        v=r['variant'];part=[a for a in val if a['variant']==v]
        y=[float(a['Dmax_mm']) for a in part];mean=fmean(y)
        r2=1-sum((float(t['pred_mm'])-a)**2 for t,a in zip(part,y))/sum((a-mean)**2 for a in y)
        equal(r2,r['r2_replay'])
        log('M10',v+'_R2',len(y),r2)
        if v=='mixup':log('M10','mixup_map_max_mm',int(r['map_rows']),float(r['map_max_abs_mm']))
    tr=tab('M10','m10_predictions')
    for r in tr:
        p=data['M10_'+r['variant'],r['obs_id']]['pred_mm']
        if p:equal(p,r['pred_mm'],2e-5)
        else:check(not r['pred_mm'],'M10 coverage')
    log('M10','diagnostic_finite',len(tr),sum(bool(t['pred_mm']) for t in tr))
    output=tab('M13','M13_replay')
    original=json.loads((work/'M13/M13_replay.json').read_text())
    for split in ('train','val','test'):
        err=[(float(t['pred_mm'])-float(t['D_mm']))**2 for t in output if t['split']==split]
        value=math.sqrt(fmean(err));equal(original[split]['rmse_mm'],value)
        log('M13','RMSE_'+split,len(err),value)
    grids=tab('M13','M13_SI5')
    log('M13','SI5_nonzero_finite',sum(int(t['n']) for t in grids),sum(int(t['finite_nonzero']) for t in grids))
    log('M13','SI5_max_mm',sum(int(t['finite_nonzero']) for t in grids),max(float(t['max_abs_difference']) for t in grids))
    paper=tab('M13','M13_Table3')
    for name,t in zip(('base','Ni','Si','W'),paper):
        check(('100' if name=='base' else name+'5') in t['file'],name)
        delta=float(t['pred_mm'])-float(t['Table3_mm'])
        equal(t['pred_mm'],t['SI5_mm'])
        check((abs(delta)<=.005)==(t['pass_005']=='True'),'Table 3')
        log('M13','Table3_delta_mm_'+name,1,delta)
    pairs=tab('M13','M13_overlap_detail')
    exact=[t for t in pairs if t['exact']=='True']
    log('M13','SI1_exact',len(pairs),len(exact))
    log('M13','SI1_exact_with_numeric_D',len(exact),sum(t['SI1_D'] not in ('None','') for t in exact))
    log('M13','SI1_exact_in_Dmax_train',len(exact),sum(t['Dmax_train']=='True' for t in exact))
    # Check the two XGBoost truncation conventions on the same rows and R9 points.
    local=tab('M11','author_predictions')
    original=tab('M11','author_checks')
    raw=tab('M11','author_replay')
    for v in ('full','mixup','cutmix'):
        rows=[t for t in local if t['variant']==v]
        for i in sorted(all_ids):
            z=[t for t in rows if t['obs_id']==i]
            check(sorted(int(t['seed']) for t in z)==list(range(1,8)),'seeds')
            ref=data['M11_archive_'+v,i]['pred_mm']
            if not ref:
                check(all(not t['pred_mm'] and not t['pred_all'] for t in z),'M11 coverage')
                continue
            equal(ref,fmean(float(t['pred_mm']) for t in z))
            extra.append(dict(model='M11_all_'+v,obs_id=i,prediction=fmean(float(t['pred_all']) for t in z),n_train=792 if v=='full' else 942))
        for row in [t for t in original if t['variant']==v]:
            seed=row['seed']
            subset=[t for t in raw if t['variant']==v and t['seed']==seed]
            check(len(subset)==len(set(t['row'] for t in subset))==198,'M11 rows')
            rec=dict(variant=v,seed=int(seed),n=len(subset),best_trees=int(row['best_trees']),all_trees=int(row['total_trees']))
            for col,pr,target in [('nn','y_nn','ref_nn'),('pred','pred_mm','ref_pred'),('all','pred_all','ref_pred')]:
                e=[abs(float(t[pr])-float(t[target])) for t in subset]
                # Source CSV is rounded to printed float32. Counts must also agree at original precision.
                same=sum(x<=1e-4 for x in e)
                check(same==int(row[col+'_n_1e4']),(v,seed,col,same,row[col+'_n_1e4']))
                rec[col+'_hits']=same
                rec[col+'_mae']=float(row[col+'_mae']);rec[col+'_max']=float(row[col+'_max'])
                equal(rec[col+'_mae'],fmean(e),1e-5)
                equal(rec[col+'_max'],max(e),1e-5)
            stopping.append(rec)
    order=read(work/'order.csv')
    check(len(order)==10 and all(int(t['changed_pairs'])==0 for t in order),'M10 order')
    for name,items in [('files',identity),('metrics',evidence),('gong_overlap',support),('diagnostics',extra),('stopping',stopping),('order',order)]:
        dest=out/(name+'.csv')
        buf=io.StringIO()
        writer=csv.DictWriter(buf,items[0].keys(),lineterminator='\n')
        writer.writeheader();writer.writerows(items)
        if verify:check(buf.getvalue().encode()==dest.read_bytes().replace(b'\r\n',b'\n'),name)
        else:
            out.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(buf.getvalue().encode())
    print('OK | 24 exact files |',len(extra),'R9 diagnostics |',len(stopping),'M11 runs')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'inputs')
    ap.add_argument('--check',dest='verify',action='store_true')
    collect(**vars(ap.parse_args()))
