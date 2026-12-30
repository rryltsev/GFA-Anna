"""Where can one new C–La phase change either residual centre?"""
from round9.w08.variants import *
def main():
    register();m,r,H,t,obs,x,y,i,j,ref=inputs();q=r/r.mean()
    pts=[];rows=[];c=Poly([0,1])
    add=pd.read_csv(D/'phase/split.csv').formula.to_list()
    for k,h in enumerate(H):
        z,p,s,w,_,_=solve(t,h,r,True)
        gap=sum(a*(v-b)**2 for a,v,b in zip(q,[0,c,1-c],z))-min((t.values-z)**2@q)
        lo,hi=gap.roots()
        assert 0<lo<hi<1 and gap.coef[2]>0
        rows.append([k+1,s,*gap.coef,lo,hi,2*lo/(1-lo),2*hi/(1-hi)])
        for label,v in [(n,coord(n,E))for n in add]+[('probe'+str(ii),np.array([0,u,1-u]))for ii,u in enumerate((lo-.001,lo,lo+.001,(lo+hi)/2,hi-.001,hi,hi+.001))]:
            tt=t.copy()
            if np.min(np.max(abs(t.values-v),axis=1))>1.e-10:tt.loc[label]=v
            b=solve(tt,h,r,True)
            delta=np.linalg.norm(b[0]-z)
            assert (gap(v[1])< -1.e-10)==(delta>1.e-9)
            pts.append([k+1,label,v[1],gap(v[1]),b[2],delta])
        tt=t.copy();tt.loc['Al7La3']=coord('Al7La3',E)
        np.testing.assert_allclose(z,solve(tt,h,r,True)[0],atol=1.e-10,rtol=0)
    a=emit('edge','centre support b0 b1 b2 Cmin Cmax nmin nmax',rows)
    emit('probes','centre formula C gap active shift',pts)
    print('C–La edge active intervals',a[['Cmin','Cmax','nmin','nmax']].to_numpy())
    # Guaranteed common xLa interval at fixed xC=0.10 for every retained base.
    out=[]
    for k in pd.read_csv(D/'limits.csv').itertuples():
        low=k.La2max;high=.9-k.Al2max
        # At either endpoint centre 1 can never be closer than centre 2.
        assert k.C1min>k.C2max and low<high
        out.append([k.base,low,high,int((x[:,2]>=low).sum()),k.C1min-k.C2max])
    plateau=emit('plateau','base La_lo La_hi covered min_gap',out)
    assert (plateau.covered==5).sum()==8
    print(plateau.iloc[:2])
if __name__=='__main__':main()
