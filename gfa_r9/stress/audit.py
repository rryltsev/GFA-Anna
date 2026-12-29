"""Offline R9 stress audit. No downloaded models or third-party packages needed."""
import sys,argparse,hashlib,math
from collections import defaultdict
from statistics import fmean
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from panels import HERE,folds,read,labels
METRICS='C hit2 best2 regret2 mae'.split()
def compare(x,y):
    if x is None:assert y=='',y
    else:assert y!='' and abs(x-float(y))<1e-10,(x,y)
def run(root,check,archive):
    if not __debug__:raise ValueError('Enable assertions')
    sys.path.insert(0,str(root.resolve()))
    from spatial.run import make_csv,eps
    from ward.fourth.src.verify_metrics import ranking
    inputs=HERE/'inputs'
    out=HERE/'tables'
    if not check:out.mkdir(exist_ok=True)
    def emit(name,table):make_csv(out/(name+'.csv'),table,check)
    files=[inputs/'cases.csv',inputs/'refits.csv',root/'results/labels.csv',root/'all_rounds/predictions.csv']
    emit('digests',[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()) for f in files])
    d=labels(root)
    cases=defaultdict(dict)
    groups=[]
    for c,s,tr,te in folds(root):
        cases[c][s]=te
        groups.append(dict(case=c,system=s,source=d[te[0]]['source_group'],n_train=len(tr),n_test=len(te),
                        sources_train=len({d[i]['source_group'] for i in tr}),n_ge5_train=sum(float(d[i]['low'])>=5 for i in tr),
                        train_ID_hash=hashlib.sha256('\n'.join(tr).encode()).hexdigest()))
    assert len(groups)==110 and len({r['train_ID_hash'] for r in groups})==76
    emit('folds',groups)
    static=defaultdict(dict)
    for r in read(root/'all_rounds/predictions.csv'):
        t=static[r['variant'],r['model_id']]
        i=r['obs_id']
        assert i not in t and d[i]['system']==r['system']
        t[i]=r['score'],r['pred_mm']
    assert len(static)==166 and all(t.keys()==d.keys() for t in static.values())
    original={r['system']:r['train_ID_hash'] for r in groups if r['case']=='all'}
    unchanged={(r['case'],r['system']) for r in groups if r['case']!='all' and r['train_ID_hash']==original[r['system']]}
    assert len(unchanged)==6
    controls=0
    baseline={r['obs_id']:r for r in read(inputs/'refits.csv') if r['case']=='all'}
    changed=defaultdict(dict)
    for r in read(inputs/'refits.csv'):
        c,i=r['case'],r['obs_id']
        if (c,d[i]['system']) in unchanged:
            assert all(r[k]==baseline[i][k] for k in r if k!='case')
            controls+=1
        assert i not in changed[c]
        t=changed[c][i]={}
        for key in r:
            if key.endswith('_mm'):
                m=key[:-3]
                a,b=static['strict',m][i]
                t[m]=r.get(m+'_score',a),r[key]
        avg=fmean(float(r['Ward_'+str(k)]) for k in range(20261228,20261231))
        t['D05_Ward']=avg,avg
        if c=='all':
            for m,vals in t.items():
                for a,b in zip(vals,static['strict',m][i]):compare(float(a) if a!='' else None,b)
    models=sorted(next(iter(changed['all'].values())))
    assert len(models)==44 and changed.keys()==cases.keys() and controls==97
    assert all(sorted(vals)==models for x in changed.values() for vals in x.values())
    assert all(set(changed[c])=={i for ids in cases[c].values() for i in ids} for c in cases)
    detail=[];summary={};comparisons=[]
    def score(c,v,m,mode,points):
        block=[];present=0
        for s,te in cases[c].items():
            y=[float(d[i]['low']) for i in te]
            x,b=zip(*(points[i] for i in te))
            present+=sum(a!='' for a in x)
            if '' in x:continue
            a=list(map(float,x))
            assert all(map(math.isfinite,a))
            res=ranking(y,a,eps(m))[0]
            mae=None if '' in b else fmean(abs(float(z)-w) for z,w in zip(b,y))
            assert mae is None or math.isfinite(mae)
            row=dict(case=c,variant=v,model_id=m,mode=mode,system=s,n=len(te),pairs=res['pairs'],
                      **{k:res[k] for k in METRICS[:-1]},mae=mae)
            block.append(row)
            if v=='strict' and m in ('H','H15','RF','D05_Ward','Random','X20_RF','DU22_CompVec','delta'):detail.append(row)
        def mean(k):
            return fmean(r[k] for r in block) if block and all(r[k]!=None for r in block) else None
        summary[c,v,m,mode]=dict(case=c,variant=v,model_id=m,mode=mode,points=present,
            n=sum(r['n'] for r in block),pairs=sum(r['pairs'] for r in block),systems=len(block),
            sources=len({d[cases[c][r['system']][0]]['source_group'] for r in block}),
            full=len(block)==len(cases[c]),**{k:mean(k) for k in METRICS})
    for c in cases:
        for (v,m),points in sorted(static.items()):score(c,v,m,'fixed',points)
        for m in models:score(c,'strict',m,'scenario',{i:t[m] for i,t in changed[c].items()})
        for m in models:
            a,b=[summary[c,'strict',m,mode] for mode in ('fixed','scenario')]
            if not (a['full'] and b['full']):continue
            h=summary[c,'strict','H','fixed']
            ref=summary['all','strict',m,'fixed']
            record=dict(case=c,model_id=m,systems=a['systems'],n=a['n'])
            for k in ('C','hit2','best2','mae'):
                if a[k] is None or b[k] is None:continue
                record['panel_'+k]=a[k]-ref[k] if ref['full'] and ref[k]!=None else None
                record['training_'+k]=b[k]-a[k]
                if k in ('C','hit2'):
                    record['flip_vs_H_'+k]=(a[k]-h[k])*(b[k]-h[k])<0 and min(abs(a[k]-h[k]),abs(b[k]-h[k]))>1e-10
            for key in ('training_mae','panel_mae'):record.setdefault(key,None)
            comparisons.append(record)
    assert len(summary)==2730
    for r in read(root/'all_rounds/summary.csv'):
        a=summary['all',r['variant'],r['model_id'],'fixed']
        for k in ['points','systems','sources','pairs','n']+METRICS:
            compare(a[k],r[k if k!='n' else 'complete_points'])
    if archive:
        for path in (archive/'sensitivity.csv',Path('round9/w14/stress.csv')):
            records=read(path)
            assert len(records)==(570 if path.name=='sensitivity.csv' else 78)
            for r in records:
                m=r.get('model_id',r.get('method'))
                a=summary[r['case'],'strict',{'RF_old':'RF','h15_core':'H15'}.get(m,m),'fixed' if m=='RF_old' else 'scenario']
                for k in ['n','pairs','systems','sources']+METRICS:
                    if k in r:
                        try:compare(a[k],r[k])
                        except AssertionError:raise ValueError((r['case'],m,k,a[k],r[k]))
            print('Verified',path.name,len(records))
    for m in models:
        for k in METRICS:
            x,y=[summary['all','strict',m,mode][k] for mode in ('fixed','scenario')]
            assert x==y or abs(x-y)<1e-12,(m,k)
    for c in cases:
        for k in METRICS[:-1]:
            assert summary[c,'strict','H','fixed'][k]==summary[c,'strict','H','scenario'][k]
    emit('summary',list(summary.values()))
    emit('changes',comparisons)
    emit('by_system',detail)
    print('Stress:',len(summary),'scores,',len(comparisons),'complete comparisons,',len(detail),'system checks')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--check',action='store_true')
    ap.add_argument('--archive',type=Path)
    run(**vars(ap.parse_args()))
