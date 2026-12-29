"""Independent validation by counting subsets with a dynamic program, then replay in memory."""
import argparse
from collections import Counter,defaultdict
import csv
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import fmean

BUDGETS=['k1','k2','k3','k5','p10','p20','p30','p50']
METRICS=['best_mm','regret_mm','hit','share']


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def assert_close(x,y):
    if abs(float(x)-float(y))>2.e-12 or not math.isfinite(float(x)+float(y)):
        raise AssertionError((x,y))


def count_maxima(fixed,pool,r):
    # dp[q][value] counts q-element subsets attaining a specified maximum.
    dp=[Counter() for _ in range(r+1)]
    dp[0][max(fixed,default=0.)]=1
    for v in pool:
        for q in range(r,0,-1):
            for current,count in dp[q-1].items():
                dp[q][max(current,v)]+=count
    if r<=2 or math.comb(len(pool),r)<=200:
        # Every two-candidate comparison is also checked by explicit enumeration.
        direct=Counter(max(fixed+list(t)) for t in combinations(pool,r))
        assert dp[r]==direct
    return dp[r]


def run(src,out):
    checks=json.loads((out/'checks.json').read_text(encoding='utf-8'))
    for folder,section in [(src,'inputs'),(out,'outputs')]:
        for filename,checksum in checks[section].items():
            assert Path(filename).name==filename
            assert sha256((folder/filename).read_bytes()).hexdigest()==checksum
    assert set(checks['inputs'])=={'labels.csv','predictions.csv','summary.csv'}
    labs={r['obs_id']:r for r in read(src/'labels.csv')}
    ids=defaultdict(list)
    for i,row in sorted(labs.items()):
        ids[row['system']].append(i)
    for r in read(out/'candidates.csv'):
        i=ids[r['system']][int(r['index'])-1]
        assert r['obs_id']==i and r['formula']==labs[i]['formula']
        assert_close(r['Dmax_mm'],labs[i]['low'])
    pred={(r['variant'],r['model_id'],r['obs_id']):r for r in read(src/'predictions.csv')}
    summaries=read(src/'summary.csv')
    summary={(r['variant'],r['model_id']):r for r in summaries}
    support={('reference','uniform'):set(ids)}
    for v,k in summary:
        support[v,k]={s for s,items in ids.items() if all(pred[v,k,i]['status']=='ok' for i in items)}
    expected={(v,k,s,b) for (v,k),subset in support.items() for s in subset for b in BUDGETS}
    evaluated={}
    enumerated=0
    for row in read(out/'by_system.csv'):
        v,k,s,b=[row[field] for field in ('variant','model_id','system','budget')]
        key=(v,k,s,b)
        assert key in expected and key not in evaluated
        y=[float(labs[i]['low']) for i in ids[s]]
        n=len(y)
        m=min(n,int(b[1:])) if b[0]=='k' else math.ceil(int(b[1:])*n/100)
        assert m==int(row['k']) and n==int(row['n'])
        if v=='reference':
            fixed=[]
            pool=list(range(n))
        else:
            x=[float(pred[v,k,i]['score']) for i in ids[s]]
            eps=0. if k.startswith('gamma') or k=='entropy' else 1.e-9
            pivot=sorted(x)[n-m]
            fixed=[j for j,val in enumerate(x) if val-pivot>eps]
            pool=[j for j,val in enumerate(x) if -eps<=val-pivot<=eps]
        assert fixed==[int(j)-1 for j in row['fixed_indices'].split()]
        assert pool==[int(j)-1 for j in row['boundary_indices'].split()]
        slots=m-len(fixed)
        a=count_maxima([y[i] for i in fixed],[y[i] for i in pool],slots)
        count=sum(a.values())
        enumerated+=int(slots<=2 or count<=200)
        assert slots==int(row['boundary_slots']) and len(pool)==int(row['boundary_n'])
        assert count==int(row['ways'])==math.comb(len(pool),slots)
        best=math.fsum(value*ways for value,ways in a.items())/count
        optimum=max(y)
        assert_close(row['optimum_mm'],optimum)
        assert int(row['leaders'])==y.count(optimum)
        result=dict(best_mm=best,regret_mm=optimum-best,hit=a[optimum]/count,share=best/optimum,k=m)
        for field,val in result.items():
            assert_close(row[field],val)
        evaluated[key]=result
    assert set(evaluated)==expected
    panels={r['panel']:set(r['included'].split()) for r in read(out/'panels.csv')}
    assert panels['full']==set(ids) and {tuple(sorted(t)) for t in panels.values()}=={tuple(sorted(t)) for t in support.values()}
    target={(name,v,k,b) for name,subset in panels.items() for (v,k),have in support.items()
            if subset<=have for b in BUDGETS}
    macros={}
    for name in ['full.csv','common.csv']:
        if name=='common.csv' and len(panels)==1:
            continue
        for row in read(out/name):
            panel,v,k,b=[row[field] for field in ('panel','variant','model_id','budget')]
            subset=panels[panel]
            key=panel,v,k,b
            assert key in target and key not in macros
            assert (panel=='full')==(name=='full.csv')
            assert int(row['systems'])==len(subset)
            values=[evaluated[v,k,s,b] for s in sorted(subset)]
            random=[evaluated['reference','uniform',s,b] for s in sorted(subset)]
            costs=[a['k'] for a in values]
            assert (sum(costs),min(costs),max(costs))==tuple(int(row[x]) for x in ('total_k','min_k','max_k'))
            result={name:fmean(a[name] for a in values) for name in METRICS}
            for metric,z in result.items():
                assert_close(row[metric],z)
            gains=[r['best_mm']-u['best_mm'] for r,u in zip(values,random)]
            assert sum(x>1e-12 for x in gains)==int(row['wins'])
            assert sum(x<-1e-12 for x in gains)==int(row['losses'])
            assert sum(abs(x)<=1.e-12 for x in gains)==int(row['ties'])
            for metric,field in [('best_mm','gain_mm'),('share','gain_share'),('hit','gain_hit')]:
                assert_close(row[field],result[metric]-fmean(a[metric] for a in random))
            if b=='k2' and subset==support[v,k] and v!='reference':
                for x,z in [('best_mm','best2'),('regret_mm','regret2'),('hit','hit2')]:
                    assert_close(result[x],summary[v,k][z])
            macros[key]=result
    assert set(macros)==target
    for row in read(out/'leaders.csv'):
        sub={k:m for (panel,v,k,b),m in macros.items() if panel=='full' and v==row['variant'] and b==row['budget']}
        assert int(row['models'])==len(sub)
        for field in ['best_mm','hit','share']:
            maximum=max(r[field] for r in sub.values())
            assert_close(row[field],maximum)
            assert set(row[field+'_models'].split())=={k for k,val in sub.items() if abs(val[field]-maximum)<1e-12}
    # Only the byte-level repeat imports the generator.
    from analyze import build
    replay=build(src,reverse=True)
    assert set(replay)==set(checks['outputs'])|{'checks.json'}
    for filename,raw in replay.items():
        assert raw==(out/filename).read_bytes(),filename
    report=dict(passed=True,system_rows=len(evaluated),macro_rows=len(macros),explicit_enumerations=enumerated,
                exact_input_files=sorted(checks['inputs']),summary_rows=len(summary),identical_replay_files=len(replay),
                script_sha256={p:sha256(Path(__file__).with_name(p).read_bytes()).hexdigest()
                               for p in ('analyze.py','verify.py')})
    (out/'verification.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    print(report)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.input,args.out)
