"""Conditional probabilities, absolute calls and fixed-size shortlists on R9."""
from pathlib import Path
from collections import defaultdict
from statistics import fmean
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod
import sys,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from calibrate import evaluate,check,same,ORIG,TRIPLES

BUDGETS=['k1','k2','k3','k5','p10','p20','p30','p50']
POS=('Al-Co-Ho','Ce-Cu-Ga')
def rank(scores,y,budget,tol):
    n=len(y)
    amount=int(budget[1:])
    k=min(amount,n) if budget[0]=='k' else (amount*n+99)//100
    cut=sorted(scores,reverse=True)[k-1]
    fixed=[j for j,z in enumerate(scores) if z>cut+tol]
    pool=[j for j,z in enumerate(scores) if abs(z-cut)<=tol]
    take=k-len(fixed)
    check(0<take<=len(pool),budget)
    total=comb(len(pool),take)
    def success(predicate):
        sure=sum(predicate(y[j]) for j in fixed)
        u=sum(predicate(y[j]) for j in pool)
        expected=sure+Q(u*take,len(pool))
        prob=Q(1) if sure else 1-Q(comb(len(pool)-u,take),total)
        return float(expected),float(prob)
    hits,p=success(lambda z:z>=5)
    leader=success(lambda z:z==max(y))[1]
    if total<=3000 and max(y)>=5:
        counts=[sum(y[j]>=5 for j in (*fixed,*subset)) for subset in combinations(pool,take)]
        same(hits,fmean(counts));same(p,fmean(z>0 for z in counts))
    return k,hits,p,leader,total
def main(root,out,verify):
    sys.path.insert(0,str(root))
    from spatial.run import read,make_csv,interval,eps
    lab={r['obs_id']:r for r in read(root/'results/labels.csv')}
    by=defaultdict(list)
    for i,r in lab.items():by[r['system']].append(i)
    ref={(r['variant'],r['model_id'],r['obs_id']):r for r in read(root/'all_rounds/predictions.csv')}
    threshold={(r['variant'],r['model_id']):r for r in read(root/'tail/tables/threshold.csv')}
    budget_ref={(r['variant'],r['model_id'],r['system'],r['budget']):r for r in read(root/'unified/tables/by_system.csv')}
    tab=defaultdict(list)
    evaluate(root,HERE,tab,lab,by,ref,threshold,read,interval)
    check(len(threshold)==146,'threshold variants')
    high={s:sum(float(lab[i]['low'])>=5 for i in ids) for s,ids in by.items()}
    check({s:n for s,n in high.items() if n}==dict(zip(POS,(4,5))),'high systems')
    for v,m in [('reference','uniform'),*sorted(threshold)]:
        extra=m=='X21_C'
        if extra:raw={r['obs_id']:r for r in read(HERE/(v+'.csv'))}
        for rep in range(11 if extra else 1):
            meta=dict(variant=v,model=m,rep=rep)
            if extra:
                seeds=TRIPLES[rep-1] if rep else ORIG
                scores={i:fmean(float(raw[i][str(seed)]) for seed in seeds) for i in lab}
            elif m=='uniform':scores={i:0. for i in lab}
            else:scores={i:float(ref[v,m,i]['score']) for i in lab}
            policies=[] if m=='uniform' else ['absolute']
            policies+=BUDGETS
            for budget in policies:
                selected=0;hit={};prob={}
                for s,ids in sorted(by.items()):
                    y=[float(lab[i]['low']) for i in ids]
                    if budget=='absolute':
                        passed=[scores[i]>=.5 if extra else float(ref[v,m,i]['pred_mm'])>=5 for i in ids]
                        k=sum(passed)
                        nh=sum(z>=5 and keep for z,keep in zip(y,passed))
                        pr=float(nh>0)
                        ways=1
                    else:
                        k,nh,pr,leader,ways=rank([scores[i] for i in ids],y,budget,eps(m))
                        if not rep and m!='uniform':
                            r=budget_ref[v,m,s,budget]
                            same(r['hit'],leader)
                            check((int(r['ways']),int(r['k']))==(ways,k),(s,v,m,budget))
                    selected+=k
                    hit[s]=nh;prob[s]=pr
                    if s in POS:
                        tab['eligible'].append(dict(**meta,budget=budget,system=s,n=len(ids),high=high[s],selected=k,
                                           expected_TP=nh,p_any=pr,ways=ways))
                tp=sum(hit.values())
                if budget=='absolute' and rep==0:
                    r=threshold[v,m]
                    for k,a in [('tp',tp),('fp',selected-tp),('tn',111-selected+tp),('fn',9-tp)]:same(r[k],a)
                tab['selection'].append(dict(**meta,budget=budget,selected=selected,expected_TP=tp,expected_FP=selected-tp,
                    recall=tp/9,precision=tp/selected if selected else None,recall_equal_systems=fmean(hit[s]/high[s] for s in POS),
                    expected_systems=sum(prob.values()),p_both=prod(prob[s] for s in POS),
                    p_neither=prod(1-prob[s] for s in POS)))
    for v in ('strict','blocked'):
        for kind,source,fields in [('probability','probability',['brier','logloss','auc','brier_system','brier_source','mean_p']),
                                   ('selection','selection',['selected','expected_TP','expected_FP','p_both'])]:
            for budget in (['absolute',*BUDGETS] if source=='selection' else ['']):
                rows=[r for r in tab[source] if r['model']=='X21_C' and r['variant']==v and r.get('budget','')==budget]
                check(len(rows)==11 and rows[0]['rep']==0,kind)
                for k in fields:
                    vals=[r[k] for r in rows[1:]]
                    tab['sensitivity'].append(dict(variant=v,task=kind,budget=budget,metric=k,original=rows[0][k],
                                    mean=fmean(vals),minimum=min(vals),maximum=max(vals),n=len(vals)))
    if not verify:out.mkdir(exist_ok=True,parents=True)
    for name,rows in tab.items():make_csv(out/(name+'.csv'),rows,verify)
    print('OK | X21_C, threshold and shortlist |', {k:len(t) for k,t in tab.items()})
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,default=HERE/'tables')
    ap.add_argument('--check',action='store_true',dest='verify')
    main(**vars(ap.parse_args()))
