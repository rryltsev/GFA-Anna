"""Retrospective Ce line, direct optimality and continuous lower-bound certificate."""
import numpy as np,pandas as pd,itertools,sys
from round9.w12.design import design,D,W,A,R,js,P
from round9.w12.rescan import save,rd
from round9.w03.yb import direct
from round8.strict import win,top,parse
from gfa_bench.phys_phases import _hull_calc,redistribute
S='Ce-Cu-Ga'
def read(name):
    t=pd.read_csv(R/(name+'.csv'),float_precision='round_trip')
    return t.loc[t.system==S].reset_index(drop=True)
def point(s):
    d=parse(s)
    return np.array([d.get(k,0)for k in S.split('-')])/sum(d.values())
def main(record=False):
    design()
    t=read('observations');assert len(t)==8
    obs=read('predictions').set_index('obs_id').loc[t.obs_id]
    old=read('phase_scores').query("scenario=='combined' and branch=='structural'").set_index('obs_id').loc[t.obs_id].updated.to_numpy()
    coords=['x1','x2','x3']
    orig=read('phase_centres').query("scenario=='combined' and branch=='structural'").sort_values('centre')[coords].to_numpy()
    base=read('phase_points').set_index('formula')[coords]
    assert len(base)==28
    v=rd(A/'Ce_samples.csv');u=rd(A/'Ce_methods.csv');n=rd(A/'Ce_Nakotte.csv')
    v=v.sort_values('x',key=lambda s:s.astype(float));assert list(v.x.astype(float))==[.2,.4,.5,.6,.8,1.,1.2,1.4]
    assert set(v.T_C)=={'800'}
    cut=[v.replace_a.iloc[0],v.replace_b.iloc[0]];two=n[n.coincident==''].formula.tolist();assert set(two)=={'CeCu1.6Ga0.4','CeCu1.2Ga0.8'}
    for p in [v,u.iloc[:2],n]:
        assert np.allclose(p[['xCe','xCu','xGa']].astype(float),np.stack(p.formula.map(point)),rtol=0,atol=1e-10)
    model=js(P('round7/structural/models.json'))['core'][S]
    r=np.array(model['radii']);q=r/r.mean()
    x=t[coords].to_numpy();y=t.low.to_numpy()
    i,j=np.where(y[:,None]<y);assert len(i)==23
    def score(centres):return -50*np.min(abs(x[:,None]-centres).sum(2),axis=1)
    def ranks(z):return [win(z,i,j)/len(i),top(z,2,y==y.max())]
    def line(a,b,z):
        v=b-a
        u=np.clip(((z-a)*q)@v/((v*q)@v),0.,1.)
        return (a+u*v-z)**2@q,u
    refH=score(np.array(model['centres']['H']));assert np.max(abs(refH-obs.H))<1e-8
    rows=[];means=[];per=[]
    for mode,site,extra in itertools.product(['R8','omit','ends','eight','segment'],['R8','EDS','ICP-OES'],[0,1]):
        name=[mode,site,extra];a=base.copy();add=[]
        if mode!='R8':a=a.drop(index=cut)
        if mode in ('ends','segment'):add+=list(v.formula.iloc[[0,-1]])
        if mode=='eight':add+=list(v.formula)
        if extra:add+=two
        if site!='R8':
            b=u[u.method==site].iloc[0];a=a.drop(index=b.replace_formula);add.append(b.formula)
        for s in add:a.loc[s]=point(s)
        mat=a.values
        assert len(np.unique(mat.round(10),axis=0))==len(a) and np.max(abs(mat.sum(1)-1))<1e-11
        mod=dict(model,phases=mat.tolist(),phase_names=list(a.index));_hull_calc(mod)
        centres=[]
        for k,hh in enumerate(model['centres']['H']):
            h=np.array(hh)
            rec=redistribute(h,r,mod['planes'],f=.15);assert rec['status']=='ok'
            z0=np.array(rec['at_frac'])
            order=np.argsort((mat-z0)**2@q)
            z,p,idx,w=direct(h,mat[order],r)
            residual=abs(.85*z+.15*p-h).max();err=abs(z-z0).max()
            loss=(mat-z)**2@q
            assert min(w)>=-1e-10 and min(z)>0 and min(p)>-1e-10 and residual<1e-11 and err<1e-7
            assert np.max(loss[order[idx]])-loss.min()<1e-10
            l,proj=line(point(v.formula.iloc[0]),point(v.formula.iloc[-1]),z)
            if mode=='segment':assert l>=loss.min()-1.e-12
            assert z[0]>1/3
            wedge,arg=line(np.array([1/3,0,2/3]),np.array([1/3,2/3,0]),z)
            rows.append(name+[k+1,','.join(a.index[order[idx]]),','.join('%.12g'%t for t in w),*z,*p,residual,err,loss.min(),l-loss.min(),.2+1.2*proj,wedge-loss.min(),2*arg/3])
            centres.append(z)
        s=score(np.stack(centres))
        if name==['R8','R8',0]:assert max(abs(s-old))<1.e-8
        means.append(name+[len(a),*ranks(refH),*ranks(s),50*abs(np.stack(centres)-orig).sum(1).max(),abs(s-old).max()])
        for label,c,first,second in zip(t.formula,y,refH,s):per.append(name+[label,c,first,second])
    for nm,arr,cols in [('centres',rows,'centre support weights Ce Cu Ga pCe pCu pGa balance dual_loss min_dist2 gap_on_segment nearest_x gap_whole_wedge wedge_Cu'),('summary',means,'n C_H Hit2_H C_H15 Hit2_H15 shift_pp max_score_delta'),('points',per,'formula diameter H H15')]:
        z=pd.DataFrame(arr,columns=('BaAl4 NaZn13 two_extra '+cols).split())
        save(z,'Ce_'+nm,record)
    print('Ce',len(means),'designs;',len(rows),'centres. Checks passed.')
if __name__=='__main__':main('--record'in sys.argv)
