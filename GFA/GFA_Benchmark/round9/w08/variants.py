"""Sensitivity only. No new point admitted to the equilibrium data."""
from round9.w08.carbon import *
from itertools import product
from numpy.polynomial import Polynomial as Poly
def emit(name,cols,rows):
    p=D/(name+'.csv')
    z=pd.DataFrame(rows,columns=cols.split())
    if '--record'in sys.argv and not p.exists():
        assert not p.exists()
        save(z,p)
    a=pd.read_csv(p,keep_default_na=False,dtype=str)
    pd.testing.assert_frame_equal(z,a.astype({c:float for c in z if z[c].dtype.kind in 'iuf'}),check_dtype=False,rtol=0,atol=1e-9)
    return z
def vacancy(t,H,r):
    # tC = x/(4+x) for La3AlC_x. V = AlLa3 + tC*(C - AlLa3).
    q=r/r.mean();a=t.loc['La2C3'].values;v0=t.loc['AlLa3'].values
    w=t.drop('La3AlC')
    T=Poly([0,1]);v=[p+T*b for p,b in zip(v0,t.loc['C'].values-v0)]
    d=[p-b for p,b in zip(v,a)]
    dot=lambda l,m:sum(u*y*g for u,y,g in zip(l,m,q))
    K=2*f/(1-f)*dot(d,d)
    gap=lambda B,z:dot(B,B)-dot(a,a)-2*dot(z,[p-b for p,b in zip(B,a)])
    az=(H[1]-f*a)/(1-f);bz=(H[0]-f*a)/(1-f)
    N=-gap(v,az)
    def root(p):
        x,=[s.real for s in p.roots()if abs(s.imag)<1e-9 and 0<s.real<.2]
        return x
    left,right=root(N),root(N-K)
    assert 0<left<right<.2
    X=lambda t:4*t/(1-t)
    print('Occupancy breakpoints',X(left),X(right))
    rows=[]
    def ck(c,label,L,U,name,g):
        p=Poly([0])+g
        pts=[L,U]+[s.real for s in p.deriv().roots()if abs(s.imag)<1.e-8 and L<s.real<U]
        z=min(pts,key=p)
        assert p(z)>-1e-12,(c,label,name,p(z))
        rows.append([c,label,L,U,X(L),X(U),name,'|'.join('%.16g'%b for b in p.coef),z,p(z)])
    ck(1,'fixed',0,.2,'vac',gap(v,bz))
    for b,B in w.iterrows():
        if b!='La2C3':ck(1,'fixed',0,.2,b,gap(B.values,bz))
    ck(2,'all',0,.2,'K',K)
    assert min(K(0),K(.2))>0
    for k,L,U in [('A',0,left),('AV',left,right),('V',right,.2)]:
        if k=='A':ck(2,k,L,U,'-N',-N)
        elif k=='AV':
            ck(2,k,L,U,'N',N);ck(2,k,L,U,'K-N',K-N)
        else:ck(2,k,L,U,'N-K',N-K)
        for b,B in w.iterrows():
            if b=='La2C3':continue
            B=B.values;g=gap(B,az);coef=2*f/(1-f)*dot(d,B-a)
            if k=='AV':g=K*g+N*coef
            if k=='V':g=g+coef+N-K
            ck(2,k,L,U,b,g)
    proof=emit('vacancy_proof','centre part lo hi xlo xhi test polynomial t_min minimum',rows)
    assert proof[proof.test=='K'].minimum.min()>0
    def expected(x):
        p=x/(4+x);w=min(1.,max(0.,N(p)/K(p)))
        pB=np.array([1.,x,3.])/(4+x)
        return w,np.array([bz,az-f/(1-f)*w*(pB-a)])
    # Rational expression for z2C. Its extrema include all stationary points.
    deriv=((N*d[1]).deriv()*K-N*d[1]*K.deriv()).roots()
    check=[0,left,right,.2]+[s.real for s in deriv if abs(s.imag)<1.e-9 and left<s.real<right]
    print('Candidate extrema',[(X(u),expected(X(u))[1][1,1])for u in check])
    return expected,list(map(X,check))
def main():
    register();m,r,H,t,obs,x,y,i,j,ref=inputs()
    variants=pd.read_csv(D/'phase/scenarios.csv');calc=pd.read_csv(D/'phase/calculated.csv')
    assert len(variants)==8 and len(calc)==9
    groups=['Al4La5','La2C3','LaC2','La3AlC','AlLa3']
    opts=[['keep','omit']+list(variants[variants.replace_formula==n].formula)for n in groups]
    cases=[];centres=[];curve=[]
    def run(mode,name,tt):
        assert tt.index.is_unique and tt.min().min()>=0
        np.testing.assert_allclose(tt.sum(1),1,rtol=0,atol=1e-11)
        zz=[solve(tt,h,r,True)for h in H];Z=np.array([o[0]for o in zz])
        s,st=stats(Z,x,y,i,j)
        assert st[:3]==[0,6,0] and abs(st[4]-.9)<1e-10
        for c,(z,p,active,w,err,bal)in enumerate(zz,1):
            centres.append([mode,name,c,active,w,*p,*z,err,bal])
        cases.append([mode,name,len(tt),zz[0][2],zz[1][2],*Z.ravel(),s[0],s[0]-ref.H.values[0],np.ptp(s),*st])
        return Z,s[0]
    for opt in product(*opts):
        tt=t.copy()
        for name,n in zip(groups,opt):
            if n=='keep': continue
            tt=tt.drop(name)
            if n!='omit':tt.loc[n]=coord(n,E)
        label='|'.join(a+'='+b for a,b in zip(groups,opt)if b!='keep')or 'R8'
        run('grid',label,tt)
    for o in calc.itertuples():
        tt=t.drop(o.replace_formula);tt.loc[o.formula]=coord(o.formula,E)
        run('calculated_only',o.scenario,tt)
    # Calculate changes for each published coordinate alone, with its own label.
    for o in variants.itertuples():
        tt=t.drop(o.replace_formula);tt.loc[o.formula]=coord(o.formula,E)
        run('single',o.scenario,tt)
    expected,special=vacancy(t,H,r)
    for h in sorted(set(list(np.arange(101)/100)+special)):
        tt=t.drop('La3AlC')
        if h>0:tt.loc['vac']=np.array([1.,h,3.])/(4+h)
        Z,s=run('vacancy',format(h,'.16g'),tt)
        w,zz=expected(h)
        np.testing.assert_allclose(zz,Z,atol=2e-10,rtol=0)
        curve.append([h,h/(4+h),w,*Z[1],s,s-ref.H.values[0]])
    emit('vacancy','x tC fraction Al2 C2 La2 score change',curve)
    a=emit('cases','kind scenario phases support1 support2 Al1 C1 La1 Al2 C2 La2 score change spread wins ties losses C Hit2',cases)
    b=emit('centres','kind scenario centre support weights pAl pC pLa zAl zC zLa error balance',centres)
    assert not b.duplicated(['kind','scenario','centre']).any()
    print(a.groupby('kind').score.agg(['size','min','max']))
    print('Cross-check and mass balance errors',b.error.max(),b.balance.max())
    assert abs(a.iloc[0].score-ref.structural_core.values[0])<1e-9
    n=len(cases)
    for o in pd.read_csv(D/'phase/split.csv',keep_default_na=False).itertuples():
        assert not o.replace_formula and 'La2C3' in t.index
        tt=t.copy();tt.loc[o.formula]=coord(o.formula,E)
        run('split',o.scenario,tt)
    assert len(cases)==n+2
    print(emit('split',' '.join(a.columns),cases[n:])[['scenario','support2','score']])
    emit('split_centres',' '.join(b.columns),centres[n*2:])
if __name__=='__main__':main()
