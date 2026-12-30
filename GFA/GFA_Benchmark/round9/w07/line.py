"""Exploratory follow-up outside the registered grid. Move one CaPd2 point on the binary edge.
Solve and bound the KKT inequalities by polynomial extrema over each interval; no gridding for endpoints.
Also check a continuous interval of coexisting feasible compositions by the derivative in x."""
from round9.w07.plane import data,D,f,np,pd,direct,sys,save
from numpy.polynomial import Polynomial as Poly
X=Poly([0.,1.]);low=.65;high=3.17/4.17
def real_roots(p,a,b):
    return [float(np.real(x))for x in p.trim(1.e-13).roots()if abs(np.imag(x))<1.e-10 and a<float(np.real(x))<b]
def only(p):
    t,=real_roots(p,low,high);return t
def extrema(p,a,b):
    v=[p(x)for x in [a,b]+real_roots(p.deriv(),a,b)]
    return min(v),max(v)
def const(t):
    return [Poly([x])for x in t]
def sub(l,r):return [a-b for a,b in zip(l,r)]
def main():
    _,r,H,pts,obs,samples,y,i,j,_=data();q=r/r.mean()
    rest=pts.drop(index='CaPd2')
    a=[1-X,Poly([0.]),X];b=const(rest.loc['CaMgPd']);c=const(rest.loc['CaPd'])
    u=sub(b,a);v=sub(c,a)
    def dot(y,z):return sum(float(w)*d*e for w,d,e in zip(q,y,z))
    def form(h,s):
        # z0=(h-f*a)/(1-f). Gap to an inactive point K is g(K)/(1-f).
        t=[hi-f*ai for hi,ai in zip(h,a)]
        def g(k):return (1-f)*(dot(k,k)-dot(a,a))-2*dot(sub(k,a),t)
        aa,ab,bb=[2*f*x for x in (dot(u,u),dot(u,v),dot(v,v))]
        l,m=-g(b),-g(c)
        if s==1:den,w1,w2=const([1.,0.,0.])
        if s==2:den,w1,w2=aa,l,Poly([0.])
        if s==3:den,w1,w2=aa*bb-ab**2,l*bb-m*ab,m*aa-l*ab
        weights=[den-w1-w2,w1,w2]
        z=[den*k-f*(w1*r1+w2*r2)for k,r1,r2 in zip(t,u,v)]
        gaps={n:den*g(const(k))+2*f*(w1*dot(sub(const(k),a),u)+w2*dot(sub(const(k),a),v))for n,k in rest.iterrows()}
        return den,weights,z,gaps
    h=H[0]
    forms={i:form(h,i)for i in [1,2,3]}
    t1=only(forms[1][-1]['CaMgPd']);t2=only(forms[2][-1]['CaPd'])
    assert low<t1<t2<high
    knots=[low,t1,t2,high]
    checks=[]
    def certify(idx,label,k,p,a,b,mode='positive'):
        l,u=extrema(p,a,b)
        if mode=='equal':assert max(abs(l),abs(u))<2e-12
        elif mode=='nonnegative':assert l>=-2.e-12,(idx,label,k,l)
        else:assert l>1e-9,(idx,label,k,l)
        checks.append([idx,a,b,label,k,mode,l,u,'|'.join('%.15g'%x for x in p.coef)])
    for idx,(den,weights,z,gaps)in forms.items():
        x0,x1=knots[idx-1:idx+1]
        def check(label,k,p,mode='positive'):certify(idx,label,k,p,x0,x1,mode)
        check('denominator','det',den)
        for i,e in enumerate(('a','CaMgPd','CaPd')):
            check('weight',e,weights[i],'nonnegative'if i<idx else 'equal')
            check('z',('Ca','Mg','Pd')[i],z[i])
        for n,p in gaps.items():
            check('gap',n,p,'equal'if n in ['CaMgPd','CaPd'][:idx-1]else'nonnegative')
        check('negative derivative','Mg',z[1]*den.deriv()-z[1].deriv()*den,'equal'if idx==1 else 'positive')
    # Second centre: CaPd remains the unique minimizer. Fixed rest checked once.
    def centre(h,x):return (h-f*x)/(1-f)
    def gap(h,k):
        z=const(centre(h,k))
        return dot(sub(a,z),sub(a,z))-dot(sub(const(k),z),sub(const(k),z))
    z2,_p,ix,_w=direct(H[1],rest.values,r);assert rest.index[ix].tolist()==['CaPd']
    certify(4,'gap','a vs CaPd',gap(H[1],rest.loc['CaPd'].values),low,high)
    # For each centre and any interval [low,L] with L<=high, a(low) is
    # the nearest Mg-free point of that interval; check derivative and a(low).
    k0=np.array([v(low)for v in a])
    base=np.vstack((k0,rest.values))
    for k,h in enumerate(H):
        z,_,ix,_=direct(h,base,r)
        assert len(ix)==1 and (ix==[0]if k==0 else rest.index[ix[0]-1]=='CaPd')
        g=gap(h,base[ix[0]])
        certify(5+k,'continuum derivative','centre '+str(k+1),g.deriv(),low,high)
    def store(name,tab):
        path=D/(name+'.csv')
        if '--record'in sys.argv:
            assert not path.exists()
            save(tab,path)
        pd.testing.assert_frame_equal(tab,pd.read_csv(path,dtype={'coefficients':str},keep_default_na=False),atol=1e-10,rtol=0,check_dtype=False)
    store('polynomials',pd.DataFrame(checks,columns='part left right test key mode minimum maximum coefficients'.split()))
    grid=sorted(set(np.linspace(low,high,1001).tolist()+knots+[1.86/2.86,2/3,.684,.7,.72,.76]))
    rows=[]
    for x in grid:
        idx=1+(x>t1)+(x>t2)
        den,weights,z,gaps=forms[idx]
        w=np.array([p(x)/den(x)for p in weights])
        z=np.array([p(x)/((1-f)*den(x))for p in z])
        mat=np.vstack(([1-x,0,x],rest.loc[['CaMgPd','CaPd']].values,rest.drop(index=['CaMgPd','CaPd']).values))
        v,prd,_,_=direct(h=H[0],a=mat,r=r)
        err=max(abs(v-z).max(),abs(prd-w@mat[:3]).max())
        assert err<1.e-9
        rows.append([x,idx,*w,*z,100*(z[1]-H[0,1]),err])
    result=pd.DataFrame(rows,columns='x part a CaMgPd CaPd zCa zMg zPd shift error'.split())
    store('moving',result)
    print('Transition x, at.% Pd:',100*t1,100*t2,'continuous checks',len(checks),'grid checks',len(grid),'max error',result.error.max())
    print(result[result.x.isin(knots+[2/3,.684,.7,.72,.76])][['x','a','CaMgPd','CaPd','shift']].round(7).to_string(index=False))
if __name__=='__main__':main()
