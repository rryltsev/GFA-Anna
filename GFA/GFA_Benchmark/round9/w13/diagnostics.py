"""Trace the three changes in pair scores, and distinguish numerical ties at integer knots."""
from round9.w13.envelope import *
def main(record=False):
    pts,r,H,obs,g=load()
    sm=get('pairs').query('system==@S').pivot(index=['lower','higher'],columns='method',values='correct')
    u=sm[sm.H!=sm.h15_core].reset_index()
    names=g.set_index('obs_id')
    for k in ['lower','higher']:
        u[k+'_formula']=u[k].map(names.formula)
        u[k+'_Dmm']=u[k].map(names.low)
    assert len(u)==3 and (u.h15_core-u.H).sum()==-1
    save('changed_pairs',u,record)
    e=get('envelope').set_index('set');a=get('rank_intervals')
    grid=a[a['set']=='vertices']
    X=g[['x1','x2','x3']].values
    y=g.low.values
    keep=~g.formula.isin(['Co63W21B16','Co56W28B16']).values
    ii=np.rint(100*X).astype(int);assert np.all(ii.sum(1)==100)
    rows=[];wins=[]
    for u in grid.itertuples():
        # Without floating point tolerances: integer half-percent scale for an interior representative.
        # For endpoints 19.299 and 29.168, choose 19.5 and 29.5 as equivalent rank cells.
        k=round(200*u.W) if abs(100*u.W-round(100*u.W))<1.e-8 else 2*int(100*u.W)+1
        z=-(2*ii[:,1]+np.maximum(0,2*ii[:,2]-k))
        for use,name in [(np.ones(len(y),bool),'all'),(keep,'no_fig4')]:
            a0=z[use];b=y[use]
            i,j=np.where(b[:,None]<b)
            good=int((a0[i]<a0[j]).sum());ties=int((a0[i]==a0[j]).sum())
            order=sorted([(int(a0[i])+int(a0[j]),i,j) for i,j in itertools.combinations(range(len(b)),2)],reverse=True)
            best=[(i,j)for m,i,j in order if m==order[0][0]]
            ok=sum(max(b[i],b[j])==b.max()for i,j in best)
            metrics=((good+ties/2)/len(i),ok/len(best))
            assert np.allclose(metrics,(u.C,u.hit2)if name=='all'else(u.C15,u.hit2_15),rtol=0,atol=1e-13)
            for i,j in best:
                vals=g[use].reset_index()
                wins.append([name,u.interval,u.left,u.right,vals.formula[i],vals.formula[j],b[i],b[j],int(max(b[i],b[j])==b.max())])
            rows.append([name,u.interval,u.left,u.right,good,ties,len(best),ok,*metrics])
        if u.interval=='point'and abs(100*u.W-round(100*u.W))<1.e-8:
            for eps in [-.75,-.25,0,.25,.75]:
                w=u.W+1.e-11*eps
                s=-100*(X[:,1]+np.maximum(0,X[:,2]-w))
                assert np.allclose(rank(s,y),(u.C,u.hit2),atol=1.e-10)
                assert np.allclose(rank(s[keep],y[keep]),(u.C15,u.hit2_15),atol=1.e-10)
    save('integer_credits',pd.DataFrame(rows,columns='case interval left right correct ties top2_options hits C hit2'.split()),record)
    save('eligible_pairs',pd.DataFrame(wins,columns='case interval left right first second D1 D2 hit'.split()),record)
    z=table(D/'maps/bounds_audit.csv').set_index('set').loc[e.index]
    for k in ['Cmin','Cmax','hit_min','hit_max','C15_min','C15_max','hit15_min','hit15_max','low','high']:
        np.testing.assert_allclose(z[{'low':'W_lo','high':'W_hi'}.get(k,k)],e[k],atol=2.e-14,rtol=0)
    print('All intervals and endpoints verified by integer comparisons and exhaustive two-item choice')
if __name__=='__main__':main('--record'in sys.argv)
