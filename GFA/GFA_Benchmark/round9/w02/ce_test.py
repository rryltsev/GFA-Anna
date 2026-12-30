"""Ce-Cu-Ga. Diagnostic for potential duplicate 1:13 structures. No registry changes."""
import sys,datetime,json
import pandas as pd,numpy as np
from round8.strict import P,R,prev,lock,js,sha,write,save,top,win,parse
from gfa_bench.phys_phases import _hull_calc,redistribute
D=P('round9/w02');S='Ce-Cu-Ga'
prior='Cu6.80CeGa6.04'
alternative='CeCu5.68Ga7.32'
def register():
    lock()
    protocol=D/'ce_protocol.json'
    h=D/'ce_protocol.sha256'
    if '--register' in sys.argv:
        assert not protocol.exists() and not h.exists()
        files=[D/'ce_test.py',D/'phase/checked.csv',D/'phase/cma216.pdf',P('round5/phases/nrp9.jpg'),
               R/'phase_points.csv',R/'predictions.csv',R/'phase_scores.csv',R/'phase_centres.csv',
               R/'observations.csv',prev/'structural/models.json',P('gfa_bench/phys_phases.py'),P('gfa_bench/metrics.py')]
        write(protocol,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
              design='Retrospective sensitivity to two positions in the 1:13 family. Start from the combined R8 structural set (28 rows incl. pure elements). All four combinations, prior only as baseline. Keep H, f=0.15, scores, ties and strict rods unchanged. Report both centre and mean product locations relative to the Ce <= 1/3 coverage. No admission to structural registry or full equilibrium cohort, no selection of a preferred variant.',prior=prior,alternative=alternative,
              sha256={p.as_posix():sha(p) for p in files}))
        h.write_text(sha(protocol),encoding='ascii')
    assert sha(protocol)==h.read_text()
    for k,v in js(protocol)['sha256'].items():assert sha(k)==v,k
def load(name):
    return pd.read_csv(R/(name+'.csv'),float_precision='round_trip').query('system==@S').reset_index(drop=True)
def main():
    register()
    d=load('observations')
    t=load('predictions').set_index('obs_id').loc[d.obs_id]
    old=load('phase_scores').query("scenario=='combined' and branch=='structural'").set_index('obs_id').loc[d.obs_id].updated.to_numpy()
    c=load('phase_centres').query("scenario=='combined' and branch=='structural'").sort_values('centre')
    orig=c[['x1','x2','x3']].values
    reg=load('phase_points').query("branch=='structural'").set_index('formula')[['x1','x2','x3']]
    assert len(reg)==28 and prior in reg.index and alternative not in reg.index
    m=js(prev/'structural/models.json')['core'][S]
    assert m['elements']==S.split('-')
    def vec(s):
        a=parse(s);return [a[k]/sum(a.values()) for k in m['elements']]
    np.testing.assert_allclose(vec(prior),reg.loc[prior],atol=1e-12)
    y=d.low.to_numpy();i,j=np.where(y[:,None]<y)
    X=d[['x1','x2','x3']].values
    assert len(y)==8 and len(i)==23 and np.allclose(X[:,0],.70)
    def rank(z):return [win(z,i,j)/len(i),top(z,2,y==y.max())]
    def distance(centres):return -50*abs(X[:,None,:]-np.array(centres)).sum(2).min(1)
    H=t.H.to_numpy()
    np.testing.assert_allclose(H,distance(m['centres']['H']),rtol=0,atol=1e-8)
    results=[];coords=[];values=[]
    for mask in [1,0,2,3]:
        a=reg.copy()
        if not mask&1:a=a.drop(index=prior)
        if mask&2:a.loc[alternative]=vec(alternative)
        p=a.values
        assert len(np.unique(p.round(9),axis=0))==len(p) and np.max(abs(p.sum(1)-1))<1e-12
        mod=dict(m,phase_names=a.index.tolist(),phases=p.tolist())
        _hull_calc(mod)
        active=[];deltas=[];errors=[]
        for k,h in enumerate(m['centres']['H']):
            o=redistribute(h,mod['radii'],mod['planes'],f=.15)
            x=np.array(o['at_frac']);b=np.array(o['products'])
            err=max(abs(.85*x+.15*b-h))
            assert min(min(x),min(b))>=-1e-7 and err<1e-8 and o['residual']<1e-7
            assert o['status'] in ('ok','boundary')
            if o['status']=='ok':active.append(x)
            shift=50*abs(x-orig[k]).sum()
            coords.append([mask,k+1,o['status'],*h,*x,*b,err,shift,h[0]<=1/3,x[0]<=1/3,b[0]<=1/3])
            deltas.append(shift);errors.append(err)
        assert active
        z=distance(active)
        if mask==1:np.testing.assert_allclose(z,old,atol=1e-8,rtol=0)
        results.append([mask,' + '.join(f for f in [prior,alternative] if f in a.index) or 'обе исключены',len(a)-3,len(y),len(i),*rank(H),*rank(z),max(deltas),max(errors),max(abs(z-old))])
        for f,di,u,v in zip(d.formula,y,H,z):values.append([mask,f,di,u,v])
    b=pd.DataFrame(results,columns='mask positions n_coords n pairs C_H Hit2_H C_H15 Hit2_H15 shift error score_delta'.split())
    save(b,D/'ce_summary.csv')
    save(pd.DataFrame(coords,columns='mask centre status hCe hCu hGa xCe xCu xGa pCe pCu pGa error shift H_inside H15_inside product_inside'.split()),D/'ce_centres.csv')
    save(pd.DataFrame(values,columns='mask formula Dmm H H15'.split()),D/'ce_scores.csv')
    print(b.to_string(index=False))
    b.columns=['Маска','Из двух позиций учтены','Координат без элементов','Составов','Пар','C H','Hit@2 H','C H15','Hit@2 H15','Макс. смещение центра, ат.%','Ошибка баланса','Макс. изменение оценки']
    b.to_csv(D/'H15_Ce-Cu-Ga.csv',index=False,sep=';',encoding='utf-8-sig',decimal=',',float_format='%.10g')
if __name__=='__main__':main()
