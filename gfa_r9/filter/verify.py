"""Independent finite-population checks. No import of the analysis module."""
from collections import Counter,defaultdict
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,product
import json
from math import ceil,comb
from pathlib import Path


def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def summarize(dist):
    assert sum(dist.values())==1
    return sum(d*p for d,p in dist.items())


@lru_cache(None)
def by_position(y,score,k):
    # Uniformly permute each tied block, then draw k positions uniformly.
    # If i<j are the best two selected positions, all other positions exceed j.
    n=len(y)
    ways=comb(n,k)
    by_rank=sorted(range(n),key=score.__getitem__,reverse=True)
    blocks=[tuple(j for j in range(n) if abs(score[j]-score[i])<=1e-9) for i in by_rank]
    assert all(blocks.count(b)==len(b) for b in blocks)
    pool=Counter()
    ordered=sorted(y,reverse=True)
    for i,t in enumerate(ordered):
        pool[t]+=Q(comb(n-i-1,k-1),ways)
    wins=Counter()
    masses=Counter()
    for j in range(1,n-k+2):
        for i in range(j):
            masses[blocks[i],blocks[j]]+=comb(n-j-1,k-2)
    for (a,b),count in masses.items():
        pairs=list(combinations(a,2) if a==b else product(a,b))
        assert a==b or set(a).isdisjoint(b)
        weight=Q(count,ways*len(pairs))
        for i,j in pairs:
            wins[max(y[i],y[j])]+=weight
    summarize(pool)
    summarize(wins)
    return pool,wins


def tied_top(candidates,ranks,keep):
    pivot=sorted((ranks[i] for i in candidates),reverse=True)[keep-1]
    always=[i for i in candidates if ranks[i]-pivot>1e-9]
    tied=[i for i in candidates if abs(ranks[i]-pivot)<=1e-9]
    return [always+list(extra) for extra in combinations(tied,keep-len(always))]


@lru_cache(None)
def exhaustive(y,first,second,k):
    subsets=tied_top(range(len(y)),first,k)
    stage1=Counter()
    stage2=Counter()
    for subset in subsets:
        stage1[max(y[i] for i in subset)]+=Q(1,len(subsets))
        pairs=tied_top(subset,second,2)
        for i,j in pairs:
            stage2[max(y[i],y[j])]+=Q(1,len(subsets)*len(pairs))
    summarize(stage1)
    summarize(stage2)
    return stage1,stage2,len(subsets)


def run(src,more,out):
    checks=json.loads((out/'checks.json').read_text(encoding='utf-8'))
    for folder,section in [(src,'sha256_input'),(out,'output')]:
        for name,hashed in checks[section].items():
            assert Path(name).name==name and sha(folder/name)==hashed
    assert checks['all_rounds_sha256']==sha(more)
    samples=defaultdict(list)
    targets={}
    for row in read(src/'labels.csv'):
        i=row['obs_id']
        samples[row['system']].append(i)
        targets[i]=Q(row['low'])
    scores={}
    for filename in [src/'predictions.csv',more]:
        for r in read(filename):
            if r['variant']=='strict' and r['status']=='ok':
                if filename==more and r['model_id']!='DU22_Magpie':
                    continue
                scores[r['model_id'],r['obs_id']]=float(r['score'])
    rows=read(out/'by_system.csv')
    seen=set()
    countH=countR=subsH=subsR=0
    error=0.
    for row in rows:
        s,q,m=row['system'],int(row['pct']),row['model']
        key=s,q,row['second']
        assert key not in seen
        seen.add(key)
        ids=samples[s]
        n=len(ids)
        k=max(2,ceil(n*q/100))
        assert int(row['k'])==k
        y=tuple(targets[i] for i in ids)
        top=max(y)
        z=tuple(scores[m,i] for i in ids)
        hp=tuple(scores['H',i] for i in ids)
        pool,wins=by_position(y,z,k)
        if comb(n,k)<=3000:
            a,b,num=exhaustive(y,(0.,)*n,z,k)
            assert (a,b)==(pool,wins) and num==comb(n,k)
            countR+=1
            subsR+=num
        h1,h2,num=exhaustive(y,hp,z,k)
        countH+=1
        subsH+=num
        for name,p,v in [('random',pool,wins),('H',h1,h2)]:
            values={'hit2':v[top],'best2_mm':summarize(v),'loss_leader1':1-p[top],
                    'loss_leader2_extra':p[top]-v[top],'loss1_mm':top-summarize(p),
                    'loss2_mm':summarize(p)-summarize(v)}
            if top>=5:
                p5=sum(w for d,w in p.items() if d>=5)
                v5=sum(w for d,w in v.items() if d>=5)
                values.update(loss_good1=1-p5,loss_good2_extra=p5-v5)
            else:
                assert row[name+'_loss_good1']==row[name+'_loss_good2_extra']==''
            for field,val in values.items():
                diff=abs(float(row[name+'_'+field])-float(val))
                assert diff<1e-12,(key,name,field,diff)
                error=max(error,diff)
    assert seen==set(product(samples,(5,10,20,30,50,100),
                        ('D05_Ward','D05_plain','RF','M10_RF','M11_NN','M11_XGB','Z22_CNN','Z23_DNN','inner_selected')))
    report=dict(passed=True,random_position_checks=len(seen),random_exhaustive_checks=countR,
                random_subsets_with_multiplicity=subsR,H_exhaustive_checks=countH,H_subsets_with_multiplicity=subsH,
                max_abs_error=error,atol=1e-12,
                scripts={k:sha(Path(__file__).with_name(k)) for k in ('analyze.py','verify.py')})
    (out/'verification.json').write_bytes((json.dumps(report,indent=2,sort_keys=True)+'\n').encode())
    print(report)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--all-rounds',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args()
    run(args.input,args.all_rounds or args.input.parent/'all_rounds'/'predictions.csv',args.out)
