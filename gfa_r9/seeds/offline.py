"""Independent check of the starting-state experiment, using only the standard library."""
from pathlib import Path
from collections import defaultdict
import json, hashlib, sys
from statistics import fmean, stdev
ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'results'
sys.path.insert(0,str(ROOT.parent/'ward/fourth/src'))
import verify_metrics as a

def main():
    outputs=json.loads((ROOT/'analysis.json').read_text('utf-8'))['outputs_sha256']
    for name,h in outputs.items():
        a.require(hashlib.sha256((ROOT/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h,name)
    y={r['obs_id']:r for r in a.read(DATA,'labels')}
    ref=a.keyed((r for r in a.read(DATA,'predictions') if r['model_id']=='H'),'variant obs_id')
    original=a.keyed((r for r in a.read(DATA,'ward_seeds') if r['model_id']=='D05_Ward'),'variant obs_id seed')
    new=a.keyed(a.read(ROOT,'ward_predictions'),'variant obs_id seed')
    seeds={r['model_id']:r['seeds'].split() for r in a.read(ROOT,'groups')}
    triples=[s for j in range(1,11) for s in seeds['T%02d'%j]]
    a.require(triples==list(map(str,range(20261301,20261331))),'seed schedule')
    for j in triples:a.require(seeds['seed_'+j]==[j],j)
    scores=a.keyed(a.read(ROOT,'predictions'),'variant model_id obs_id')
    totals=a.keyed(a.read(ROOT,'metrics'),'variant model_id')
    spread=a.keyed(a.read(ROOT,'spread'),'variant group metric')
    a.require(len(scores)==10800 and len(totals)==90 and len(new)==7440,'size')
    for var in ['strict','blocked']:
        for i in y:
            key=var,i,'20261228'
            a.number(new[key]['score'],float(original[key]['score']),key)
        for model,ss in seeds.items():
            groups=defaultdict(list)
            for i,r in y.items():
                k=var,model,i
                if model=='H':
                    score,mm=(float(ref[var,i][t]) for t in ['score','pred_mm'])
                else:
                    store=original if model.startswith('original') else new
                    score=mm=fmean(float(store[var,i,j]['score']) for j in ss)
                a.check_row(scores[k],dict(score=score,pred_mm=mm,observed_mm=float(r['low'])),k)
                groups[r['system']].append((float(r['low']),score,mm))
            stats=[]
            for v in groups.values():
                obs,rank,p=zip(*v)
                t=a.ranking(obs,rank,1e-9)[0]
                t['mae']=fmean(abs(x-z) for x,z in zip(obs,p))
                t['rmse']=fmean((x-z)**2 for x,z in zip(obs,p))**.5
                stats.append(t)
            agg={field:fmean(r[field] for r in stats) for field in ['mae','C','hit2','regret2','rmse']}
            agg['micro_C']=sum(r['right']+r['tied']*.5 for r in stats)/sum(r['pairs'] for r in stats)
            a.check_row(totals[var,model],agg,(var,model))
        for (v,kind,metric),row in spread.items():
            if v!=var:continue
            vals=[float(r[metric]) for (u,m),r in totals.items() if u==v and r['group']==kind]
            a.check_row(row,dict(n=len(vals),mean=fmean(vals),sd=stdev(vals),minimum=min(vals),maximum=max(vals)),(v,kind,metric))
    print(f'OK | {len(outputs)} files | {len(scores)} predictions | {len(totals)} summaries | {len(spread)} spread rows')
if __name__=='__main__':main()
