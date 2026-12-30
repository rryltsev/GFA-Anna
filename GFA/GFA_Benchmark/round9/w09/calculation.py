"""Model sensitivity, separately drawn CALPHAD bands, after seeing other results."""
from round9.w09.section import *
def main():
    register()
    reg,R0,V,h,r,q=get_models()
    df=reserve();X=df[E].values;u=score(X,h);code=ordercode(u)
    other=pd.read_csv(A/'cal.csv');assert len(other)==500
    old=pd.read_csv(D/'bands.csv');old=old[old.case=='contours'].set_index('T_K')
    rows=[];checks=[]
    for T,b in other.groupby('T_K'):
        G=groups(b);assert set(G)=={'mu','Ta2'}
        z,m,at=certify(h,q,G);p=m[4];s=score(X,z);sg=ordercode(s)
        assert np.array_equal(code,sg)
        k=q+1/(sum(1/q)-1/q)
        dw=np.sqrt(at[0][0]/k)
        zn,_,ii,w=independent(h,r,grid(G,256))
        assert max(abs(zn-z))<3.e-5
        yy=old.loc[T,['zCo','zNi','zTa']].to_numpy(dtype=float)
        rows.append([T,*p,*z,z[2]-dw[2],z[2]+dw[2],max(abs(zn-z)),max(abs(score(X,yy)-s)),sum(sg!=code)])
        assert at[1][1]=='Ta2'
        # Difference between vertical at Ni - Co = 0.02 and closest point in the H metric.
        for source,file in [('model','cal'),('digitized','other')]:
            t=pd.read_csv(A/(file+'_fit.csv'))
            row=t[(t.T_K==T)&(t.phase=='mu')&(t.side=='upper')]
            if not len(row):continue
            one=row.iloc[0]
            assert abs(one.Ni-one.Co-.02)<1e-5
            checks.append([T,source,one.Ta,p[2]if source=='model'else old.loc[T,'pTa']])
    t=pd.DataFrame(rows,columns='T_K pCo pNi pTa zCo zNi zTa Ta_min Ta_max mesh_max_dx max_difference_vs_drawing changed'.split())
    emit('cal_compare',t)
    emit('section_cut',pd.DataFrame(checks,columns='T_K source Ta_at_diff02 Ta_active'.split()))
    print(t[['T_K','pTa','zTa','max_difference_vs_drawing','changed']].round(6).to_string(index=False))
if __name__=='__main__':main()
