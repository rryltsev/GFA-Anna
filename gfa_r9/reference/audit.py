"""Evaluate the public diagnostics without software or source files from the authors."""
from statistics import fmean
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import math,sys,argparse,hashlib,csv
HERE=Path(__file__).resolve().parent
PINS={'diagnostics':'DF647EAE9725075AEEF1CEF002BDDBE6420A307ABEF7EC02F5EE19B3F853D50F',
      'files':'23B8D31B2B532376E44EE0D9C8A7598A166C170B7EC3A01793C2D1EFAAD74829',
      'gong_overlap':'DC2312216EF7C899D47A27D630F4E3A7CCBF66D0F8373E56D754984C7F53EC6A',
      'metrics':'9046F61DE0E16CA995536AFAB6A8D513504CE5A050F0521700B3B5D2E2F76152',
      'order':'74A7B7E3F0E0CADB1A2C8187D2E6669F5AFE74BB1517FA289D97103A56550245',
      'stopping':'B14D2070253CDDB2A823DFA14B0886BE710F890AE18EC0529D5D0B981EA18F89'}
def check(ok,name):
    if not ok:raise ValueError(name)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(name):
    p=HERE/'inputs'/(name+'.csv')
    check(hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==PINS[name],name)
    return read(p)
def eq(x,y):
    check(abs(float(x)-float(y))<1e-10,(x,y))
def sign(a,b):return int(a>b)-int(a<b) if abs(a-b)>1e-9 else 0

def metrics(y,p,mm):
    pairs=list(combinations(range(len(y)),2))
    score=fmean(.5+.5*sign(y[i],y[j])*sign(p[i],p[j]) for i,j in pairs if y[i]!=y[j])
    cut=sorted(p)[-2]
    required={i for i,a in enumerate(p) if a>cut+1e-9}
    possible=[max(y[i],y[j]) for i,j in pairs if required<={i,j} and min(p[i],p[j])>=cut-1e-9]
    return dict(C=score,hit2=possible.count(max(y))/len(possible),best2=fmean(possible),
                mae=fmean(abs(a-b) for a,b in zip(y,mm)),bias=fmean(b-a for a,b in zip(y,mm)))
def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    labels=read(root/'results/labels.csv')
    lab={r['obs_id']:r for r in labels}
    systems=sorted({r['system'] for r in labels if 'Yb' not in r['system']})
    targets=[r['obs_id'] for r in labels if r['system'] in systems]
    check(len(targets)==56 and len(systems)==5,'subset')
    logs=load('files')
    check(all(t['identical']=='True' for t in logs) and Counter(t['method'] for t in logs)==
          {'M05':3,'M09':2,'M10':4,'M11':6,'M13':9},'replayed tables')
    source={(t['stage'],t['table']):t['sha256'] for t in read(root/'evidence/inputs/sources.csv')}
    for r in logs:
        if (r['stage'],r['table']) in source:check(source[r['stage'],r['table']]==r['sha256'],'provenance')
    stats={r['metric']:float(r['value']) for r in load('metrics')}
    checks={r['check']:r for r in read(root/'evidence/inputs/checks.csv')}
    eq(stats['max_feature_difference'],checks['features_max_abs']['value'])
    ref=read(root/'evidence/inputs/additional.csv')
    for name in ('base','mixup'):
        eq(stats[name+'_R2'],next(t['observed'] for t in ref if t['test']==name and t['model']=='M10'))
    eq(stats['RMSE_test'],next(t['observed'] for t in ref if t['test']=='RMSE test SI3'))
    check(sum(abs(v)<=.005 for k,v in stats.items() if k.startswith('Table3_delta_mm_'))==2,'table3')
    matches=load('gong_overlap')
    check(len(matches)==len(set(t['obs_id'] for t in matches))==stats['exact_nominals']==8,'Gong')
    eq(sum(t['diameter_agrees']=='True' for t in matches),stats['matching_target'])
    conflicts=[lab[t['obs_id']]['formula'] for t in matches if t['diameter_agrees']=='False']
    check(conflicts==['Ho55Al25Co20'],'conflict')
    for t in matches:check(lab[t['obs_id']]['system']==t['system'],'source label')
    orders=load('order')
    check(sum(int(t['n']) for t in orders)==112 and sum(int(t['changed_raw']) for t in orders)==24,'M10 values')
    comparisons=sum(int(t['runs'])*int(t['pairs']) for t in orders)
    check(comparisons==43596 and not sum(int(t['changed_pairs']) for t in orders),'M10 ranks')
    allp=read(root/'all_rounds/predictions.csv')
    scores={(t['variant'],t['model_id'],t['obs_id']):t for t in allp}
    orig={(t['variant'],t['model_id'],t['system']):t for t in read(root/'all_rounds/by_system.csv')}
    diagnostics=load('diagnostics')
    shared={(t['model'],t['obs_id']):float(t['prediction']) for t in diagnostics}
    check(len(shared)==len(diagnostics)==183,'diagnostics')
    results=[];long=[];effects=[]
    original=['M10_base','M10_mixup','M11_archive_full','M11_archive_mixup','M11_archive_cutmix']
    for m in original:
        check({i for i in lab if scores['diagnostic',m,i]['pred_mm']}==set(targets),m)
    for m in ('M09_44','M09_43','M09_33','M11_all_full','M11_all_mixup','M11_all_cutmix'):
        expect=set(targets) if m.startswith('M11') else {i for i in lab if lab[i]['system']=='Al-C-La'}
        check({k for q,k in shared if m==q}==expect,m)
    for selection,group,methods in [
        ('five_systems',systems,['Median','H','D05_Ward','delta','M10_DPN','M10_RF','M11_NN','M11_XGB',
                                *original,'M11_all_full','M11_all_mixup','M11_all_cutmix']),
        ('Al-C-La',['Al-C-La'],['Median','H','D05_Ward','M09_RF16','M09_RF16_pruned','M09_44','M09_43','M09_33'])]:
        for m in methods:
            rows=[]
            mode='diagnostic' if m in original else 'additional' if m.startswith(('M09_4','M09_3','M11_all_')) else 'strict'
            for s in group:
                ids=[i for i,r in lab.items() if r['system']==s]
                y=[float(lab[i]['low']) for i in ids]
                if mode=='additional':p=mm=[shared[m,i] for i in ids]
                else:
                    p=[float(scores[mode,m,i]['score']) for i in ids]
                    mm=[float(scores[mode,m,i]['pred_mm']) for i in ids]
                values=metrics(y,p,mm)
                if mode!='additional':
                    for k,v in values.items():eq(v,orig[mode,m,s][k])
                t=dict(subset=selection,variant=mode,model=m,system=s,n=len(y),**values)
                rows.append(t);long.append(t)
                if m.startswith('M11_all_'):
                    name=m[8:]
                    before=[float(scores['diagnostic','M11_archive_'+name,i]['pred_mm']) for i in ids]
                    err=[abs(a-b) for a,b in zip(before,mm)]
                    pairs=[(i,j) for i,j in combinations(range(len(ids)),2) if y[i]!=y[j]]
                    changes=sum(sign(before[i],before[j])!=sign(p[i],p[j]) for i,j in pairs)
                    effects.append(dict(model=name,system=s,n=len(y),pairs=len(pairs),changed_pairs=changes,
                                        max_abs=max(err),mean_abs=fmean(err)))
            results.append(dict(subset=selection,variant=mode,model=m,systems=len(rows),n=sum(r['n'] for r in rows),
                                **{k:fmean(t[k] for t in rows) for k in values}))
    matches=[]
    runs=load('stopping')
    for v in ('full','mixup','cutmix'):
        g=[r for r in runs if r['variant']==v]
        check(sorted(int(t['seed']) for t in g)==list(range(1,8)),'seeds')
        subset=[t for t in effects if t['model']==v]
        eq(sum(t['pairs'] for t in subset),248)
        for k in ['nn','pred','all']:
            total=sum(int(t['n']) for t in g)
            hits=sum(int(t[k+'_hits']) for t in g)
            if k=='pred':eq(hits,checks[v+'_pred_match_1e4']['value'])
            matches.append(dict(model=v,stage=k,n=total,within_1e4=hits,fraction=hits/total,
                                mean_abs=fmean(float(t[k+'_mae']) for t in g),max_abs=max(float(t[k+'_max']) for t in g)))
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for k,rows in [('by_system',long),('comparison',results),('stopping',effects),('agreement',matches)]:
        make_csv(out/(k+'.csv'),rows,verify)
    print('OK | 24 reference files, 8 Gong matches, 183 diagnostic scores,',comparisons,'M10 pair comparisons')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',dest='verify',action='store_true')
    main(**vars(ap.parse_args()))
