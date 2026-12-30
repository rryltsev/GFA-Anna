from .data import *
from .physics import predict_cached,score_compositions
import os,time,concurrent.futures
def tables():
    a=js('inputs/pilot_properties.json');b=js('engine/data/inputs.json')
    r=a['r_pm'];h={tuple(sorted(x.split()[:2])):float(x.split()[2]) for x in P('raw/tak.tsv').read_text().splitlines()[1:]}
    assert len(h)==2628 and all(r[e]==v for e,v in b['r_pm'].items())
    for k,v in (a['h_kJ_mol']|b['h_kJ_mol']).items():assert h[tuple(sorted(k.split('-')))]==v,k
    return r,h
def solve(s):
    r,h=tables()
    return predict_cached(s,r,h,cache_dir='cache/physical',prior=True,free_energy=True)
def calc(g,m):
    X=g[['x1','x2','x3']].to_numpy()
    S=score_compositions(X,m)
    S['W_reserve']=np.where(np.isfinite(S['W']),S['W'],S['negP'])
    for k in ['H','W','fixed','random']:
        p=m['centres'].get(k,[])
        if k=='random':p=np.random.default_rng(20261228+int(hashlib.sha256(g.system.iloc[0].encode()).hexdigest()[:6],16)).dirichlet([1]*3,2).tolist()
        for i in range(2):
            S['d'+k+str(i+1)]=50*abs(X-p[i]).sum(1) if len(p)>i else np.nan
    return pd.DataFrame(S,index=g.obs_id)
def predict():
    d=pd.read_parquet('data/analysis.parquet')
    systems=sorted(d.system.unique())
    t=time.perf_counter();models={}
    with concurrent.futures.ProcessPoolExecutor(int(os.getenv('GFA_JOBS','6'))) as pool:
        for i,(s,m) in enumerate(zip(systems,pool.map(solve,systems)),1):
            models[s]=m
            if i%50==0 or i in (10,len(systems)):print(i,len(systems),round(time.perf_counter()-t,2),flush=True)
    write('data/solutions.json',models)
    c=[]
    for s,m in models.items():
        for k,p in m['centres'].items():
            for n,x in enumerate(p or [[None]*3],1):
                c.append(dict(system=s,method=k,branch=n if p else 0,x1=x[0],x2=x[1],x3=x[2],status=m['status'][k],cache_key=m['cache_key']))
    pd.DataFrame(c).to_parquet('centres.parquet',index=False)
    pred=pd.concat([calc(g,models[s]) for s,g in d.groupby('system')]).reindex(d.obs_id)
    pred.to_parquet('data/physics.parquet');print(pred.count())
if __name__=='__main__':predict()
