"""Exploratory only. Input is a local copy of the Foundry HF data or the 73-row excerpt.
Uses no network by default. Do not generalize an observation on two small systems.
"""
import argparse, hashlib, re, json
from collections import Counter
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from audit import R, m, plans, custom, Problem, out, seen, key, here, combinations
def extract(f):
    pairs=re.findall(r'([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)',f)
    if not pairs or ''.join(''.join(k) for k in pairs)!=f:raise ValueError(f)
    amounts={a:float(b) for a,b in pairs}
    if len(amounts)!=len(pairs) or min(amounts.values())<=0 or abs(sum(amounts.values())-100)>.05:raise ValueError(f)
    return {i:x/sum(amounts.values()) for i,x in amounts.items()}
def vector(c):
    # Fixed table of elements, not fitted on the test data.
    if not c.keys()<=R.keys():raise KeyError(c)
    x=np.array(list(c.values()))
    r=np.array([R[a] for a in c.keys()])
    rm=x@r
    return [c.get(e,0) for e in sorted(R)]+[len(x),-x@np.log(x),rm,np.sqrt(x@(1-r/rm)**2),np.ptp(r)]
def concord(y,z,eps=1e-9):
    i,j=np.triu_indices(len(y),1)
    good=(y[i]!=y[j])
    diff=(z[i]-z[j])*np.sign(y[i]-y[j])
    win=(diff>eps).astype(float)+.5*(abs(diff)<=eps)
    return win[good].sum(),good.sum()
def run(df):
    df=df.loc[df['index'].between(0,72),['index','FORMULA','quality','logRc']].sort_values('index').reset_index(drop=True)
    assert df['index'].tolist()==list(range(73)) and df.quality.eq('expt').all()
    df['logRc']=df.logRc.round(6)
    digest=hashlib.sha256(df.to_csv(index=False,float_format='%.6f',lineterminator='\n').encode()).hexdigest()
    print('sha256 canonical subset',digest)
    if (here/'reference/rc.sha256').exists():
        assert digest==(here/'reference/rc.sha256').read_text().strip(),'Dataset has changed. Inspect before use.'
    invalid=df.FORMULA.map(lambda x:abs(sum(map(float,re.findall(r'\d+\.?\d*',x)))-100)>.05)
    assert df['index'][invalid].tolist()==[6,58]
    df=df[~invalid].reset_index(drop=True)
    c=df.FORMULA.map(extract)
    df['system']=c.map(lambda a:key('-'.join(a)))
    assert not c.map(lambda v:tuple(sorted(v.items()))).duplicated().any()
    counts=Counter(s for s in df.system if s.count('-')==2 and s not in seen)
    systems=sorted(s for s,n in counts.items() if n>=2)
    assert systems==['Cu-Pd-Si','Mg-Nd-Ni']
    ban=[set(s.split('-')) for s in list(seen)+systems]
    keep=c.map(lambda v:not any(b<=set(v) for b in ban))
    assert not df[keep].system.isin(systems).any()
    print('Train:',sum(keep),'Test:',df.system.isin(systems).sum(),'N exact train systems:',df[keep].system.nunique())
    X=np.array([vector(a) for a in c])
    y=-df.logRc.to_numpy()
    forest=RandomForestRegressor(n_estimators=500,max_features=1.0,min_samples_leaf=1,random_state=20261228,n_jobs=1)
    forest.fit(X[keep],y[keep])
    pred=forest.predict(X)
    from prior_adapter import earlier
    details=[];scores=[];root_logs=[]
    for s in systems:
        e=s.split('-')
        idx=df.index[df.system==s].to_numpy()
        x=np.array([[c[i][a] for a in e] for i in idx])
        p=Problem(dict(r_pm=R,h_kJ_mol={a+'-'+b:h for (a,b),h in zip(combinations(e,2),custom(s)['h12_h13_h23'])}),s)
        _,pts=plans(s)
        extra,logs=earlier(s)
        pts.update(extra);root_logs.extend(logs)
        z={name:-m.dst(x,u) for name,u in pts.items()}
        z.update(negMax=-x.max(axis=1),negP=p.B(x),S_ideal=-(x*np.log(x)).sum(1),RF=pred[idx])
        u=y[idx];leaders=u==max(u)
        if s=='Mg-Nd-Ni':
            for method in ['W','H']:
                assert np.ptp(z[method]-100*z['negMax'])<1.e-7
        L=x[leaders]
        d10=100*np.maximum(0,L[:,None,:]-pts['W'][None,:,:]/.90).sum(-1).min()
        print(s,'W10 bound',d10,'H majority-only bound',100*max(0,np.min(L.max(axis=1))-(2-np.sqrt(2))))
        for name,v in z.items():
            hits,n=concord(u,v)
            best=np.flatnonzero(v.max()-v<1.e-9)
            scores.append(dict(system=s,method=name,n=len(idx),pairs=n,correct=hits,C=hits/n,
                d_atpct=-max(v[leaders]) if name in pts else None, W10_lower_bound_atpct=d10 if name=="W" else None,
                chosen='|'.join(df.FORMULA.iloc[idx[best]]),obs_leader='|'.join(df.FORMULA.iloc[idx[leaders]]),
                top1_fraction=leaders[best].mean()))
        for j,i in enumerate(idx):
            details.append({'system':s,'source_index':int(df['index'].iloc[i]),**{name:v[j] for name,v in z.items()}})
    pd.DataFrame(root_logs).to_csv(out/'pilot_roots.csv',index=False)
    a=pd.DataFrame(scores)
    print(a.round(4).to_string(index=False))
    a.to_csv(out/'pilot_rc_metrics.csv',index=False,float_format='%.9g')
    pd.DataFrame(details).to_csv(out/'pilot_rc_scores.csv',index=False,float_format='%.9g')
    (out/'pilot_split.json').write_text(json.dumps(dict(train=df.loc[keep,'index'].tolist(),test=df.loc[df.system.isin(systems),'index'].tolist(),checksum=digest),indent=2))
    print('Macro:',a.groupby('method').C.mean().round(4))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    ap=argparse.ArgumentParser()
    arg=ap.add_mutually_exclusive_group(required=True)
    arg.add_argument('--csv')
    arg.add_argument('--hf',action='store_true')
    opt=ap.parse_args()
    if opt.hf:
        from datasets import load_dataset
        frame=load_dataset('foundry-ml/dataset_metallicglass_rc',split='train').to_pandas()
    else:frame=pd.read_csv(opt.csv)
    run(frame)
