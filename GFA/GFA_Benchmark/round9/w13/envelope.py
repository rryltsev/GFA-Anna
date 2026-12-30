"""Sharp first-centre ranges for any additional product compositions in B-Co-W.
Intersection of disks in a 2D coordinate chart, checked also by constrained optimization."""
from round9.w13.phase import *
from scipy.optimize import minimize
def feasible(t,h,q):
    # G = T^T Q T. In coordinates y=R (B,W), metric becomes Euclidean.
    T=np.array([[1.,0.],[-1.,-1.],[0.,1.]])
    e=np.array([0.,1.,0.]);R=np.linalg.cholesky(T.T@(q[:,None]*T)).T
    L=T@np.linalg.inv(R)
    centres=(h-F*F*t.values)/(1-F*F)
    radii=F*np.sqrt((t.values-h)**2@q)/(1-F*F)
    c=centres[:,[0,2]]@R.T
    A=np.vstack((-L,L));b=np.r_[e,h/(1-F)-e]
    candidates=[];obj=L[2];perp=np.array([[0,-1],[1,0]])
    def add(v):
        if (np.linalg.norm(c-v,axis=1)-radii).max()<1.e-11 and max(A@v-b)<1.e-11:candidates.append(v)
    for i,(p,r) in enumerate(zip(c,radii)):
        for sign in [-1,1]:add(p+sign*r*obj/np.linalg.norm(obj))
        for a,offset in zip(A,b):
            distance=(offset-a@p)/np.linalg.norm(a)
            if abs(distance)>r+1.e-12:continue
            u=a/np.linalg.norm(a)
            for sign in [-1,1]:add(p+distance*u+sign*np.sqrt(max(0,r*r-distance**2))*(perp@u))
        for j in range(i):
            v=c[j]-p;d=np.linalg.norm(v)
            assert d>1e-12
            u=v/d
            distance=(d*d+r*r-radii[j]**2)/(2*d)
            if abs(distance)>r+1.e-12:continue
            for sign in [-1,1]:add(p+distance*u+sign*np.sqrt(max(0,r*r-distance**2))*(perp@u))
    for i,j in itertools.combinations(range(len(A)),2):
        if abs(np.linalg.det(A[[i,j]]))>1.e-12:add(np.linalg.solve(A[[i,j]],b[[i,j]]))
    assert candidates
    z=np.stack(candidates)@L.T+e
    lo=z[z[:,2].argmin()];hi=z[z[:,2].argmax()]
    # Independent raw composition formulation, no transformed disks.
    def fun(y):
        x=e+T@y;p=(h-(1-F)*x)/F
        return np.r_[x,p,(t.values-x)**2@q-(p-x)**2@q]
    checks=[]
    for sign,ref in [(1,lo),(-1,hi)]:
        v=minimize(lambda y:sign*y[1],h[[0,2]],method='SLSQP',constraints=[dict(type='ineq',fun=fun)],options=dict(ftol=1e-12,maxiter=700))
        assert min(fun(v.x))>-1.e-8 and abs(v.fun-sign*ref[2])<1.e-8,(v.message,ref)
        checks.append(abs(v.fun-sign*ref[2]))
    return lo,hi,max(checks)
def main(record=False):
    check();pts,r,H,obs,g=load()
    h=H[0];q=r/r.mean();y=g.low.values;x=g[['x1','x2','x3']].values
    keep=~g.formula.isin(['Co63W21B16','Co56W28B16']).values
    assert min(h)>F
    assert np.max(x[:,0])<(H[:,0].min()-F)/(1-F)
    assert np.min(x[:,1])>H[:,1].max()/(1-F)
    assert np.max(x[:,2])<(H[1,2]-F)/(1-F)
    assert abs(x*100-np.rint(100*x)).max()<1.e-9
    # The mandatory B vertex alone bounds z_B; both centres are Co-poor and B-rich.
    qp=q[0]+q[1]*q[2]/(q[1]+q[2]);a=np.array([1.,0,0])
    bmax=(h[0]-F*F+F*np.sqrt(((h-a)**2@q)/qp))/(1-F*F)
    co2max=H[1,1]/(1-F)
    assert 1-bmax-co2max>max(x[:,2])
    assert (h[1]-F)/(1-F)>co2max
    scenarios={'vertices':pts['core'].loc[E],**pts,'omit_boride':pts['core'].drop(index='W3CoB6'),'replace_boride':pts['core'].drop(index='W3CoB6').copy(),'omit_WB':pts['core'].drop(index='WB'),'only_boride':pts['core'].loc[E+['W3CoB6']]}
    scenarios['replace_boride'].loc['W3CoB3']=position('W3CoB3')
    def evaluate(w,x,y):
        z=-100*(x[:,1]+np.maximum(0,x[:,2]-w))
        i,j=np.where(y[:,None]<y)
        fix,allowed,need=take(z,2)
        return [len(i),win(z,i,j),*rank(z,y)]
    regions=[];bounds=[];examples=[];caps=[]
    for s,t in scenarios.items():
        low,high,err=feasible(t,h,q)
        left=low[2];right=high[2]
        assert left<right
        # All knots and rank ties of these piecewise linear scores lie at integer at.% W.
        grid=sorted({left,right}|{i/100 for i in range(101) if left<i/100<right})
        arms=[('point',u,u)for u in grid]+[('open',u,v)for u,v in zip(grid,grid[1:])]
        trial=[]
        for kind,l,u in sorted(arms,key=lambda r:(r[1],r[2])):
            target=(l+u)*.5
            zz=low+(high-low)*(target-left)/(right-left)
            p=(h-(1-F)*zz)/F
            loss=(t.values-zz)**2@q
            margin=loss.min()-(p-zz)**2@q
            assert min(p)>-1.e-10 and abs(p.sum()-1)<1.e-10 and margin>-1.e-11
            np.testing.assert_allclose(score(x,[zz]),-100*(x[:,1]-zz[1]+np.maximum(0,x[:,2]-target)),atol=1.e-9,rtol=0)
            stats=evaluate(target,x,y)+evaluate(target,x[keep],y[keep])
            assert np.allclose(stats[2:4],rank(score(x,[zz]),y),atol=1.e-10)
            regions.append([s,kind,l,u,target,*stats]);trial.append(stats)
            # p is a constructive witness, not an observed phase.
            examples.append([s,kind,target,*zz,*p,margin])
        for kind,u in [('min',low),('max',high)]:
            p=(h-(1-F)*u)/F;loss=(t.values-u)**2@q
            support='|'.join(t.index[abs(loss-(p-u)**2@q)<1.e-9])
            bounds.append([s,kind,*u,*p,support,err])
        result=np.array(trial)
        caps.append([s,len(t),left,right,*[v for i in [2,3,6,7]for v in [min(result[:,i]),max(result[:,i])]],err,bmax,co2max,1-bmax-co2max])
    for name,rows,keys in [('envelope',caps,'set n low high Cmin Cmax hit_min hit_max C15_min C15_max hit15_min hit15_max optimizer_error B_max Co2_max W_switch'),('edge_points',bounds,'set bound B Co W pB pCo pW contacts error'),('rank_intervals',regions,'set interval left right W pairs nwin C hit2 pairs15 wins15 C15 hit2_15'),('witness',examples,'set interval W_test B Co W pB pCo pW slack')]:
        save(name,pd.DataFrame(rows,columns=keys.split()),record)
    print('Sharp analytic ranges and',len(regions),'points/open intervals, independently checked')
if __name__=='__main__':main('--record'in sys.argv)
