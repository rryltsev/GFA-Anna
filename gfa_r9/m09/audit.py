"""Review matched M09 folds and score refits offline (standard library only)."""
from collections import defaultdict
from itertools import combinations
from statistics import fmean
from pathlib import Path
from hashlib import sha256
from math import isfinite
import sys,argparse

sys.path.insert(0,str(Path(__file__).resolve().parent))
from design import HERE,SEEDS,N,plans,read,ensure
HASH={'blocked_controls':'EDFD0263DEF065140DF9B1032FEA213D56D18F61D30E148BC8884E52AC54F333',
      'blocked_predictions':'CB76972A356E8C3A4E7E5B04F6BDA17278F2FF04FCA755A8E7E3DF7604EE93AC',
      'features':'C85834214531A30CB857F7C0BA1A0EDC8A9F7862AF5D506864EADF0FDD29DA88',
      'strict_controls':'758C63BA7ADD05E5E93E2D99B5E97D0EE92021F929DB182D104F198824D727F3',
      'strict_predictions':'B3AEDB3858349F98F06189C529CF9016E3FF1860D8226CE6C9348EA40FE174A3'}
TOL=1e-9
MET=('mae','C','hit2','best2','bias')
FIELDS=('n','locked','neighbors','sources','train_mean',*MET)
def eq(a,b):
    ensure(abs(float(a)-float(b))<1e-11,(a,b))
def scores(y,p):
    ensure(len(y)==len(p) and all(isfinite(x) for x in p),'pred')
    pairs=list(combinations(range(len(y)),2))
    c=fmean(.5 if abs(p[i]-p[j])<=TOL else float((p[i]>p[j])==(y[i]>y[j]))
            for i,j in pairs if y[i]!=y[j])
    t=sorted(p)[-2]
    needed={i for i,x in enumerate(p) if x>t+TOL}
    outcomes=[max(y[i],y[j]) for i,j in pairs if needed<={i,j} and min(p[i],p[j])>=t-TOL]
    return dict(mae=fmean(abs(a-b) for a,b in zip(p,y)),C=c,hit2=outcomes.count(max(y))/len(outcomes),
                best2=fmean(outcomes),bias=fmean(a-b for a,b in zip(p,y)))

def check_inputs(k):
    path=HERE/'inputs'/(k+'.csv')
    ensure(sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper()==HASH[k],k)
    return read(path)

def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import make_csv
    lab=read(root/'results/labels.csv')
    ensure([r['obs_id'] for r in check_inputs('features')]==[r['obs_id'] for r in lab],'features')
    expected={(m['system'],m['mode'],m['rep']):m for m,_,_ in plans(root)}
    ref={(r['variant'],r['system'],r['model_id']):r for r in read(root/'all_rounds/by_system.csv')}
    base={(r['variant'],r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv')
          if r['model_id'].startswith('M09_RF16')}
    details={};sources={}
    for v in ('strict','blocked'):
        ctrl={(r['system'],r['mode'],r['obs_id'],int(r['seed'])):float(r['pred']) for r in check_inputs(v+'_controls')}
        for r in check_inputs(v+'_predictions'):
            s,m,i=r['system'],r['mode'],int(r['rep'])
            key=v,s,m,i
            ensure(r['variant']==v and key not in details,key)
            if v=='strict':
                check=expected.pop((s,m,i))
                for k,x in check.items():
                    if isinstance(x,str):ensure(r[k]==x,(key,k))
                    else:eq(r[k],x)
            test=[t for t in lab if t['system']==s]
            sources[s]=test[0]['source_group']
            y=[float(t['low']) for t in test]
            p=list(map(float,r['pred'].split()))
            sc=scores(y,p)
            if i==0:
                model='M09_RF16' if m=='full' else 'M09_RF16_pruned'
                for a,b in zip(test,p):
                    k=a['obs_id'];z=base[v,model,k]
                    eq(z['pred_mm'],b)
                    eq(z['n_train'],r['n'])
                    ensure(z['train_hash']==r['train_hash'],key)
                    eq(fmean(ctrl.pop((s,m,k,seed)) for seed in SEEDS),b)
                for k in MET:eq(sc[k],ref[v,s,model][k])
            details[key]=dict(variant=v,system=s,mode=m,rep=i,**{k:int(r[k]) for k in FIELDS[:4]},
                              train_mean=float(r['train_mean']),**sc)
            d=details[key]
            if i:
                pr=details[v,s,'pruned',0]
                eq(d['n'],pr['n']);eq(d['locked'],pr['locked'])
                if m.startswith('match'):eq(pr['train_mean'],d['train_mean'])
                if m=='match_source':eq(pr['sources'],d['sources'])
                if m=='free':eq(d['neighbors'],details[v,s,'match100',i]['neighbors'])
                ensure(0<=d['neighbors']<=pr['n']-d['locked'],key)
        ensure(not ctrl,'controls')
    ensure(not expected and len(details)==1306,'coverage')
    agg=defaultdict(list)
    for (v,s,m,i),r in details.items():
        agg[v,m,i].append(r)
    means={}
    for (v,m,i),rows in agg.items():
        for kind in ('systems','sources'):
            src=sorted({sources[a['system']] for a in rows})
            u=dict(variant=v,unit=kind,mode=m,rep=i,systems=len(rows),source_groups=len(src))
            for k in FIELDS:
                if kind=='systems':u[k]=fmean(a[k] for a in rows)
                else:u[k]=fmean(fmean(a[k] for a in rows if sources[a['system']]==group) for group in src)
            means[v,kind,m,i]=u
    def summarize(items):
        parts=defaultdict(list)
        for (v,s,m,i),r in items.items():parts[v,s,m].append(r)
        ans=[]
        for (v,s,m),rows in parts.items():
            pr=items[v,s,'pruned',0];full=items[v,s,'full',0]
            if s in ('systems','sources') and m=='match_source':
                # Only the two folds with within-source substitution are eligible.
                cohort={a['system'] for a in agg[v,m,1]}
                ensure(len(cohort)==2 and len({sources[q] for q in cohort})==2,cohort)
                pr={k:fmean(details[v,q,'pruned',0][k] for q in sorted(cohort)) for k in FIELDS}
                full={k:fmean(details[v,q,'full',0][k] for q in sorted(cohort)) for k in FIELDS}
            ensure(sorted(a['rep'] for a in rows)==([0] if m in ('pruned','full') else list(range(1,N+1))),m)
            u=dict(variant=v,group=s,mode=m,systems=rows[0].get('systems',1),
                   source_groups=rows[0].get('source_groups',1),samples=len(rows))
            for k in FIELDS:u[k]=fmean(r[k] for r in rows)
            for k in MET:
                u['pruned_'+k]=pr[k];u['delta_'+k]=u[k]-pr[k]
            u['gain_share']=(pr['mae']-u['mae'])/(pr['mae']-full['mae'])
            for k in ('mae','C','best2'):
                values=sorted(r[k] for r in rows)
                u[k+'_min']=values[0];u[k+'_max']=values[-1]
                u[k+'_wins']=sum((x-pr[k])*(-1 if k=='mae' else 1)>1e-12 for x in values)
            ans.append(u)
        return ans
    comparisons=[]
    for variant,cohort in [('strict','match100'),('strict','match_source'),('blocked','match100')]:
        systems=sorted({r['system'] for r in agg[variant,cohort,1]})
        for m in ('Median','H','D05_Ward','delta','RF','M09_RF16','M09_RF16_pruned'):
            z=[ref[variant,s,m] for s in systems]
            comparisons.append(dict(variant=variant,cohort=cohort,systems=' '.join(systems),model=m,
                test_n=sum(int(r['n']) for r in z),**{k:fmean(float(r[k]) for r in z) for k in MET}))
    tables={'runs':list(details.values()),'by_system':summarize(details),'summary':summarize(means),
            'comparison':comparisons}
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for k,rows in tables.items():make_csv(out/(k+'.csv'),rows,verify)
    print('OK | 486 reference seed values, 21714 ensemble predictions |',{k:len(a) for k,a in tables.items()})

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',dest='verify',action='store_true')
    main(**vars(ap.parse_args()))
