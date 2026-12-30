"""Supplementary check only. No new Dmax pairs, no change to R8.
The Mg-rich corner is opposite the earlier patent's Yb-rich data.
Here the formal minima of both centres are attainable in a shared extension.
"""
from round9.w07.plane import intersect,direct,D,f,np,pd,sys,save
from round9.w06.geometry import inputs,curve
from round9.w06.variants import vec
def main():
    m,old,_,_,_,pts,_=inputs()
    obs=pd.read_csv(D/'light/extra.csv',keep_default_na=False)
    assert list(obs.formula)==['Mg69Zn27Yb4','Mg68.6Zn26.7Yb4.7','Mg67.5Zn27.7Yb4.8']
    assert obs.protocol.nunique()==2 and list(obs.kind)==['exact','bound','bound']
    X=np.array([vec(k)for k in obs.formula]);H=np.array(m['centres']['H'])
    r=np.array(m['radii']);q=r/r.mean()
    k=q+1/(np.sum(1/q)-1/q)
    check=[];out=[]
    for case,t in [('pure',pts.loc[['Mg','Yb','Zn']]),('all',pts)]:
        a=t.values
        pmin=[];zmin=[]
        for i,h in enumerate(H):
            assert min(h[1:])>f
            # Yb is feasible even at zero residual Mg.
            v=np.array([0.,1.,0.])
            lo=(h-f*f*v-f*np.sqrt((h-v)**2@q/k))/(1-f*f)
            assert min(lo)>0
            z,p,g=intersect(h,q,a)
            left=z.min(0);right=z.max(0)
            assert min(left[1:]-X[:,1:].max(0))>0 and X[:,0].min()>right[0]
            ix=z[:,0].argmin();pmin.append(p[ix]);zmin.append(z[ix])
            check.append([case,i+1,*left,*right,*p[ix],*z[ix],'mathematical only'])
        ext=np.vstack([pmin,a])
        bot=[];top=[]
        for i,h in enumerate(H):
            low=direct(h,ext,r)[0]
            assert abs(low-zmin[i]).max()<1e-10
            bot.append(low)
            u=direct(h,a,r)[0]
            assert abs(u[0]-h[0]/(1-f))<1e-10
            top.append(u)
        for label,z in [('H',H),('lower',np.array(bot)),('upper',np.array(top))]:
            y=curve(z,X)
            assert abs(y-100*(z[:,0].max()-X[:,0])).max()<1e-9
            assert np.allclose(y-y[0],[0,.4,1.5])
            for t,yy in zip(obs.itertuples(),y):
                out.append([case,label,t.formula,t.kind,t.Dmm,yy,yy-100*(H[:,0].max()-vec(t.formula)[0])])
    def store(n,z,c):
        a=pd.DataFrame(z,columns=c.split());path=D/(n+'.csv')
        if '--record'in sys.argv:
            assert not path.exists()
            save(a,path)
        pd.testing.assert_frame_equal(a,pd.read_csv(path),check_dtype=False,atol=1.e-9,rtol=0)
        return a
    store('additional_proof',check,'case centre Mg_min Yb_min Zn_min Mg_max Yb_max Zn_max p_Mg p_Yb p_Zn z_Mg z_Yb z_Zn status')
    a=store('additional',out,'case variant formula kind Dmm score shift')
    print('Already covered system, additional Mg-rich samples, exact shifts with common extensions, 0 evaluable pairs')
    print(a[a.formula==obs.formula.iat[0]].round(7).to_string(index=False))
if __name__=='__main__':main()
