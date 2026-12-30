"""Paired diagnostic of the fraction vs percent ambiguity. Not used to choose the main model."""
import argparse
from pathlib import Path
from zhang import prepare,fit,infer,design,torch,pd,np,SEEDS
from train import splits,clean,read,write
from verify import series_scores


def run(base,out):
    prepare()
    seed=SEEDS[0]
    device='cuda' if torch.cuda.is_available() else 'cpu'
    d=read(base/'labels.csv')
    p=pd.read_csv(out/'seeds.csv',float_precision='round_trip',dtype={'obs_id':str})
    p=p.loc[p.seed.eq(seed)&p.model_id.eq('Z22_CNN')]
    cache={}
    rows=[]
    for name,u,t in splits(base):
        a,_=clean(u,'Z22_CNN')
        ids=tuple(a.index.tolist())
        if ids not in cache:
            x=design(a)*100.
            y=a.low.to_numpy()
            model,_=fit(x,y,seed,device)
            cache[ids]=model
            print('scale',name,flush=True)
        original=p[p.fold.eq(name)].set_index('obs_id').loc[t.index]
        pred=infer(cache[ids],design(t)*100.,device)
        for idx,v in zip(t.index,pred):
            rows.append(dict(obs_id=idx,seed=seed,fold=name,variant='blocked' if name=='blocked' else 'strict',
                             system=t.loc[idx,'system'],series=d.loc[idx,'series_id'],y_mm=d.loc[idx,'low'],
                             fraction_mm=original.loc[idx,'pred_mm'],percent_mm=v))
    write(out/'scale_pairs.csv',rows)
    scores=[]
    for variant,g in pd.DataFrame(rows).groupby('variant'):
        assert set(g.obs_id)==set(d.index) and len(g)==len(d)
        for mode in ('fraction_mm','percent_mm'):
            v=g[mode].values
            c=[]
            for (sys,sid),sub in g.groupby(['system','series']):
                c.append(dict(system=sys,series=sid,**series_scores(sub.y_mm.to_numpy(),sub[mode].to_numpy())))
            metrics=pd.DataFrame(c).groupby('system')[['C','hit2','mae']].mean().mean().to_dict()
            scores.append(dict(variant=variant,seed=seed,mode=mode,negative=int((v<0).sum()),n=len(v),
                               min_mm=v.min(),max_mm=v.max(),**metrics))
    print(pd.DataFrame(scores).to_string(index=False))
    write(out/'scale.csv',scores)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.base,args.out)
