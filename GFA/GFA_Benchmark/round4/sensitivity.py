"""Prespecified variations in transcription or admission. No retraining."""
from round4.cohort import *
from gfa_bench.metrics import evaluate_series
from gfa_bench.physics import score_compositions,predict_system
from gfa_bench.predict import tables

def fromfile(path):
    rows=[]
    for a in csv.DictReader(open(R/path,encoding='utf-8-sig'),delimiter='\t'):
        y=normalize(parse(a['formula']));s='-'.join(y)
        l,h,ol,oh=interval(a['Dmm']);x=list(y.values())
        rows.append(dict(a,system=s,series_id=s,track='rod',target='Dmax_mm',family=max(y,key=y.get),seen=False,screened=False,
             low=l,high=h,open_low=ol,open_high=oh,x1=x[0],x2=x[1],x3=x[2]))
    return pd.DataFrame(rows)
def run():
    from round4.phasefit import verify,L,inventory_models
    verify()
    d=read()
    r,h=tables()
    target=set(js(R/'locked.json')['target'])
    rows=[];ph=[];extra=[];mp=[]
    for label,path,folder in [('include_38','light/yb_all.tsv','partial'),('Hui_XRD','light/er_recheck.tsv','h15')]:
        g=fromfile(path)
        s=g.system.iat[0]
        if s=='Mg-Yb-Zn':
            a=g[g.location!='T1.38']
            assert dict(zip(a.formula,a.Dmm))==dict(zip(d.formula[d.system==s],d.Dmm[d.system==s]))
        if s=='Al-Co-Er':
            assert s not in js(R/'design.json')['excluded']
        v=predict_system(s.split('-'),r,h)
        x=g[['x1','x2','x3']].to_numpy()
        pred=score_compositions(x,v)
        scores=pd.DataFrame({k:pred[k] for k in ['W','negP','H']})
        out,_=evaluate_series(g,scores,v)
        prev=pd.read_csv(R/'systems.csv').set_index('system').loc[sorted(target-{s})]
        for z in out:
            k=z['method']
            rows.append(dict(z,scenario=label,systems=len(prev)+1,macro=(prev[k].sum()+z['C'])/(len(prev)+1)))
        file,mask=('phases.csv','allowlist.csv') if folder=='h15' else ('partial.csv','partial_allowlist.csv')
        if s in set(pd.read_csv(L/mask).system):
            for mode in ['core','binary','extended']:
                m=inventory_models(L/file,[s],r,h,mode=mode,allowlist=L/mask)[s]
                A=score_compositions(x,m)
                S=pd.DataFrame({k:A[k] for k in ['H','H15','HE','HE15','W','W10']})
                assert np.allclose(S.H,scores.H)
                rr,_=evaluate_series(g,S,m)
                ph.extend(dict(w,scenario=label,folder=folder,mode=mode) for w in rr)
                mp.append(dict(scenario=label,mode=mode,model=m))
                extra.append(g[['formula','Dmm','system']].join(S).assign(mode=mode))
    save(rows,R/'sensitivity.csv');save(ph,R/'sensitivity_H15.csv');write(R/'sensitivity_models.json',mp)
    save(pd.concat(extra),R/'sensitivity_predictions.csv')
    print(pd.DataFrame(rows)[['scenario','method','n','pairs','C','macro']].round(4).to_string(index=False))
    print(pd.DataFrame(ph).query("mode=='core'")[['scenario','method','C']].round(4).to_string(index=False))
if __name__=='__main__':run()
