"""Descriptive Fourier-mode check. A permutation of atom labels is held for each whole history."""
import argparse
from pathlib import Path
import numpy as np
from review import E, OUT, ROOT, read, save, digest
import json

def mode_score(f,z,draws=2000,seed=0):
    # Use exactly the same 31 saved production frames as the reference q6 screen.
    n=len(z)
    waves=np.exp(2j*np.pi*f)
    fixed=(n**2-np.abs(waves.sum(axis=1))**2)/(n-1)
    a=np.transpose(waves,(1,0,2)).reshape(n,-1)
    transform=np.concatenate([a.real,a.imag],axis=1)
    labels=np.array([29,28,40])
    fractions=(z[None,:]==labels[:,None]).mean(axis=1)
    norm=fractions*(1-fractions)
    def signal(ids):
        weights=(ids[:,None,:]==labels[None,:,None])-fractions[None,:,None]
        scores=(weights.reshape(-1,n)@transform).reshape(len(ids),3,2,len(f),3)
        pwr=(scores**2).sum(axis=2)/norm[None,:,None,None]/fixed[None,None,:]
        return pwr
    p=signal(z[None,:])[0]
    sel=np.unravel_index(p.mean(axis=1).argmax(),(3,3))
    signal0=p[sel[0],:,sel[1]]
    mean=signal0.mean()
    rng=np.random.default_rng(seed)
    null=[]
    for i in range(0,draws,100):
        ids=np.stack([rng.permutation(z) for _ in range(min(100,draws-i))])
        null.extend(signal(ids).mean(axis=2).max(axis=(1,2)))
    return dict(element=E[sel[0]],axis='abc'[sel[1]],p_all=mean,p_first=signal0[:15].mean(),p_last=signal0[-15:].mean(),
                fixed_orderings=len(null),larger_count=int(np.sum(np.array(null)>=mean)),
                reference_median=np.median(null),reference_q95=np.quantile(null,.95),reference_q99=np.quantile(null,.99),
                seed=seed)

def main(src):
    dst=OUT/src.name
    rows=[]
    for result in read(dst/'window_check.csv'):
        sid=result['state']
        rep=int(result['rep'])
        if sid.startswith('REF') or not result.get('max_mean_power'):continue
        folder=Path(sid)/f'r{rep}'
        file=ROOT/'completed'/'21570264'/'results'/folder/'frames.npz'
        assert digest(file)==json.loads((src/'results'/folder/'done.json').read_bytes())['hashes']['frames.npz']
        with np.load(file) as ds:
            summary=mode_score(ds['frac'][500::10],ds['Z'],seed=1000*int(sid)+rep)
        assert abs(summary['p_all']-float(result['max_mean_power']))<1e-7
        rows.append(dict(state=sid,rep=rep,**summary))
    save(dst/'longwave.csv',rows)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('snapshot',type=Path)
    main(p.parse_args().snapshot)
