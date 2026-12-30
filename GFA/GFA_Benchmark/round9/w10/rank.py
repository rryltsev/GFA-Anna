"""Outer bounds for predicted pair differences using only nonnegative balance.
No recorded diameters in solver. Independent feasible boxes retain more choices
than a shared physical phase list, so a sign change inside these boxes is inconclusive.
"""
from round9.w10.plan import *
from scipy.optimize import linprog
from itertools import combinations
B=np.vstack([np.eye(3),-np.eye(3)])
def distance(X,Z):
    d=X[:,None]-np.array(Z)
    assert np.max(abs(abs(d).max(2)-abs(d).sum(2)/2))<1e-10
    return abs(d).max(2).min(1)
def limits(h):
    lo=np.maximum((h-f)/(1-f),0)
    hi=np.minimum(h/(1-f),1)
    assert lo.sum()<1<hi.sum() and np.all(lo<=hi)
    return np.column_stack([lo,hi])
def cuts(h,q):
    # Feasible y=(p-z) : ||h-z||_q <= f ||e-z||_q for each pure e.
    # Project ellipsoids onto the simplex plane. Circumscribed half-planes.
    angle=np.arange(96)*2*np.pi/96
    dirs=np.column_stack([np.cos(angle),np.sin(angle),np.zeros_like(angle)])
    dirs=np.vstack((dirs,B))
    dual=1/q
    dualnorm=np.sqrt(((dirs**2)@dual)-((dirs@dual)**2)/sum(dual))
    ell=[]
    for e in np.eye(3):
        center=(h-f*f*e)/(1-f*f)
        R=f*np.sqrt((h-e)**2@q)/(1-f*f)
        ell.append(dirs@center+R*dualnorm)
    return dirs,np.min(ell,axis=0)
def restrict(box,A,b):
    out=[]
    for a in B:
        sol=linprog(-a,A_ub=A,b_ub=b,A_eq=[[1,1,1]],b_eq=[1],bounds=list(box),method="highs")
        assert sol.success
        out.append(-sol.fun)
    return np.column_stack([-np.array(out[3:]),np.array(out[:3])])
def interior(h,q):
    # If z_i <= eps, some component phase has a_i >= p_i.
    # Transfer weight to pure vertex of largest z_j among j!=i.
    i=h.argmin();alpha=q[i]+1/(sum(1/q)-1/q[i])
    eps=1e-4
    if min(h)>f:return 'balance',0.,0.
    left=alpha*((h[i]-eps)/f)**2
    k=np.array([j for j in range(3)if j!=i])
    m=min(.5,min(h[k])/(1-f))
    right=sum(q[k])*(m+eps)**2+q[i]*eps**2
    assert left>right and min(h[k])>f
    return 'vertices',left,right
def upper(x,y,boxes,planes):
    """max over translational balance boxes of d(x)-d(y).
    Fix j for the subtracted minimum over centres at y.
    Other centres can independently maximize d_i(x). Enumerate the six
    supporting linear pieces of d_j(x) and constrain t by each cap.
    """
    best=-np.inf
    for j,box in enumerate(boxes):
        # Maximum distance at x over each other box with simplex constraint.
        def cap(b):
            l,h=b.T
            l=np.maximum(l,1-h.sum()+h);h=np.minimum(h,1-b[:,0].sum()+b[:,0])
            return max(abs(h-x).max(),abs(l-x).max())
        ceil=min([cap(b)for k,b in enumerate(boxes) if k!=j]+[1.])
        cols=np.column_stack([-B,np.zeros(6),-np.ones(6)])
        for a in B:
            # t<=a@(x-z); v>=B@(y-z)
            A=np.vstack([cols,np.r_[a,1,0]])
            c=np.r_[-B@y,a@x]
            if planes:
                dirs,vals=planes[j]
                A=np.vstack([A,np.column_stack([dirs,np.zeros((len(dirs),2))])])
                c=np.r_[c,vals]
            sol=linprog([0,0,0,-1,1],A_ub=A,b_ub=c,A_eq=[[1,1,1,0,0]],b_eq=[1],
                        bounds=list(box)+[(-1,ceil),(0,1)],method='highs')
            assert sol.success,sol.message
            z=sol.x[:3]
            val=min(abs(x-z).max(),ceil)-abs(y-z).max()
            assert val>=-sol.fun-1e-8
            best=max(best,-sol.fun)
    assert best<=abs(x-y).max()+1e-9
    return best
def main():
    registration();R0,V=tables()
    table=inputs()
    bounds=[];values=[];pairs=[]
    rng=np.random.default_rng(271828)
    for s in systems:
        a=table[table.system==s];X=a.iloc[:,2:5].values;labels=list(a.formula)
        model=predict_h_phase(s,R0,V)
        H=np.array(model['centres']['H'])
        boxes=np.array([limits(h)for h in H])
        S=-100*distance(X,H)
        assert max(abs(S-score_compositions(X,model,elements=s)['H']))<1e-8
        q=np.array(model['radii']);q=q/q.mean()
        planes=[cuts(h,q)for h in H]
        box2=np.array([restrict(b,*c)for b,c in zip(boxes,planes)])
        for i,h in enumerate(H):
            bounds.append([s,i+1,*h,*boxes[i,:,0],*boxes[i,:,1],*interior(h,q),*box2[i,:,0],*box2[i,:,1]])
        for i,u in enumerate(labels):values.append([s,u,S[i]])
        always=set(np.where((boxes[:,:,0]>1e-8).all(1))[0])
        assert always==(set()if s==s2 else {0}if s==s1 else {1})
        if s==s1:
            assert boxes[0,0,0]>max(X[:,0])and boxes[1,0,0]>boxes[0,0,1]
            assert all(boxes[0,1:,1]<X[:,1:].min(0))
            assert np.max(abs(S-S[0]-100*(X[:,0]-X[0,0])))<1e-10
        if s==s2:
            assert np.all(boxes[:,0,1]<X[:,0].min()) and np.all(boxes[:,1,0]>X[:,1].max())
        for active,opt in [([0,1],False),([0,1],True)]+[(act,False)for act in ([0],[1])if always<=set(act)]:
            bound=box2 if opt else boxes
            cut=planes if opt else None
            # Independent random samples inside each support envelope as a sanity check.
            centers=[]
            for j in active:
                Z=(H[j]-f*rng.dirichlet([.4]*3,16000))/(1-f)
                if opt:
                    # Near h ensures enough points for both ellipses
                    Z=H[j]+.25*(Z-H[j])
                    for e in np.eye(3):
                        Z=Z[((Z-H[j])**2@q)<=f*f*((Z-e)**2@q)]
                Z=Z[Z.min(1)>1e-8][:4096]
                assert len(Z)==4096
                centers.append(Z)
            Z=np.stack(centers,axis=1)
            scores=-100*abs(X[None,:,None,:]-Z[:,None,:,:]).max(3).min(2)
            for i,j in combinations(range(len(X)),2):
                # S(j)-S(i) = 100 * ( d(i)-d(j) ).
                lo=-100*upper(X[j],X[i],bound[active],cut);hi=100*upper(X[i],X[j],bound[active],cut)
                sample=scores[:,j]-scores[:,i]
                assert lo-2e-8<=min(sample) and hi+2e-8>=max(sample)
                if len(active)==2:assert lo-2e-8<=S[j]-S[i]<=hi+2e-8
                typ='+'if lo>1e-8 else '-'if hi< -1e-8 else '0'if max(abs(lo),abs(hi))<1e-8 else '>=0'if lo>=-1e-8 else '<=0'if hi<=1e-8 else '?'
                if s==s1:assert typ=='+'and abs(lo-hi)<1e-8
                if s==s2:assert 2.2-1e-8<=lo<=hi<=3.+1e-8
                pairs.append([s,'vertices'if opt else 'balance','+'.join(str(k+1)for k in active),labels[i],labels[j],S[j]-S[i],lo,hi,typ,min(sample),max(sample)])
    for name,cols,data in [('limits','system centre h1 h2 h3 l1 l2 l3 u1 u2 u3 proof lhs rhs L1 L2 L3 U1 U2 U3',bounds),('H','system formula H',values),('envelopes','system set retained first second delta_H lower upper sign sample_min sample_max',pairs)]:
        a=pd.DataFrame(data,columns=cols.split())
        emit(name,a)
    print(a.groupby(['system','set','retained','sign']).size())
    print(a[a.system==s2].to_string(index=False))
if __name__=='__main__':main()

