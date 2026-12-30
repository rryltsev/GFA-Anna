"""Retrospective Ca-Mg-Pd extension. Drop the last anchor. Cover every subset of R8
compounds via active-set inequalities. No empirical probabilities or equilibrium inferred."""
from round9.w07.plane import intersect,direct,D,f,np,pd,sys,save,data,combinations,E
from math import comb
def store(name,cols,rows):
    tab=pd.DataFrame(rows,columns=cols.split());file=D/(name+'.csv')
    if '--record'in sys.argv:
        assert not file.exists()
        save(tab,file)
    pd.testing.assert_frame_equal(tab,pd.read_csv(file,keep_default_na=False),check_dtype=False,atol=1e-10,rtol=0)
    return tab
def main():
    m,r,H,pts,obs,x,y,i,j,ref=data();q=r/r.mean()
    v=pts.loc[E].values
    low=[];extra=[];entries=[]
    for c,h in enumerate(H):
        # Ca and Pd coordinates of h exceed f. Direction to pure Pd feasible even at zMg=0.
        k=q+1/(np.sum(1/q)-1/q);a=v[2]
        edge=(h-f*f*a-f*np.sqrt((h-a)**2@q/k))/(1-f*f)
        assert edge.min()>0
        z,p,_=intersect(h,q,v)
        assert z[:,0].min()>x[:,0].max() and z[:,2].min()>x[:,2].max()
        ix=np.argmin(z[:,1]);low.append(z[ix]);extra.append(p[ix])
        entries.append([c+1,*edge,*z.min(0),*z.max(0),*z[ix],*p[ix],'mathematical only'])
    attained=np.array([direct(h,np.vstack((extra,v)),r)[0]for h in H])
    assert np.max(abs(attained-low))<1.e-11
    upper=np.array([direct(h,v,r)[0]for h in H])
    assert abs(upper[:,1]-H[:,1]/(1-f)).max()<1.e-10
    store('pure','centre Pd_only_Ca Pd_only_Mg Pd_only_Pd Ca_min Mg_min Pd_min Ca_max Mg_max Pd_max z_Ca z_Mg z_Pd p_Ca p_Mg p_Pd status',entries)
    print('Any extension with 3 pure vertices, attainable score shift',100*(attained[:,1].max()-H[:,1].max()),100*(upper[:,1].max()-H[:,1].max()))
    ns=list(pts.drop(index=E).index);n=len(ns);assert n==21
    names=ns+E;mat=pts.loc[names].values;u=mat**2@q
    masks=np.arange(1<<n,dtype=np.int32)
    def weight(ids):return sum(1<<int(i)for i in ids if i<n)
    def desc(ids):return '|'.join(names[i]for i in ids)
    def phases(v):return desc(i for i in range(n)if int(v)&(1<<i))
    def partition(h,idx):
        cases=[];assigned=np.full(1<<n,-1,dtype=np.int16)
        for l in range(1,4):
            for block in combinations(range(len(mat)),l):
                ix=list(block);ax=mat[ix]
                if l==1:w=np.ones(1)
                else:
                    diff=ax[1:]-ax[0]
                    B=2*f*(diff*q)@diff.T
                    if np.linalg.matrix_rank(B,tol=1e-14)<l-1:continue
                    A=2*(diff*q)@(h-f*ax[0])-(1-f)*(u[ix[1:]]-u[ix[0]])
                    b=np.linalg.solve(B,A);w=np.r_[1-b.sum(),b]
                if min(w)<1e-12:continue
                z=(h-f*(w@ax))/(1-f)
                if z.min()<=0:continue
                dist=(mat-z)**2@q;gap=dist-dist[ix[0]]
                assert abs(gap[ix]).max()<1e-9
                if gap[n:].min()< -1.e-10:continue
                must=weight(ix);other=np.where(gap< -1.e-10)[0];forbid=weight(other)
                assert not must&forbid
                take=(masks&(must|forbid))==must
                # If faces are degenerate, use deterministic first representative.
                for j in np.unique(assigned[take]):
                    if j!=-1:assert np.max(abs(np.array(cases[j][4:7])-z))<1e-9
                take&=assigned<0
                count=take.sum()
                if not count:continue
                cnt=len(cases)
                assigned[take]=cnt
                cases.append([idx,cnt,desc(ix),'|'.join('%.13g'%v for v in w),*z,must,forbid,desc(other),count])
        assert assigned.min()>=0 and sum(r[-1]for r in cases)==1<<n
        return assigned,cases
    a,L=partition(H[0],1);b,R=partition(H[1],2)
    store('supports','centre id support weights Ca Mg Pd required forbidden omitted count',L+R)
    keys=a.astype(np.int32)*len(R)+b;cnts=np.bincount(keys)
    rows=[];size=np.array([int(t).bit_count()for t in range(1<<n)],dtype=np.int8)
    for t in np.flatnonzero(cnts):
        l,k=divmod(t,len(R));active=np.flatnonzero(keys==t)
        ix=active[size[active].argmax()]
        z=np.array([L[l][4:7],R[k][4:7]])
        witness=pts.loc[E+phases(ix).split('|')]if ix else pts.loc[E]
        for c,h in enumerate(H):
            z0=direct(h,witness.values,r)[0]
            assert np.max(abs(z[c]-z0))<1e-10
        score=-50*abs(x[:,None,:]-z).sum(2).min(1)
        assert np.max(abs(score-100*(z[:,1].max()-x[:,1])))<1e-10
        rows.append([l,k,L[l][2],R[k][2],len(active),size[ix],int(ix),phases(ix),100*(z[0,1]-z[1,1]),100*(z[:,1].max()-H[:,1].max())])
    joint=store('joint','id1 id2 support1 support2 count largest mask retained delta_Mg shift',rows)
    d1=np.array([v[5]for v in L])[a];d2=np.array([v[5]for v in R])[b]
    assert min(abs(d1-d2))>1e-10
    second=(d2>d1);assert second.any()
    flag=weight([ns.index(v)for v in ['CaPd','CaPd2']])
    assert not (masks[second]&flag).any()
    r2=[]
    for v in range(n+1):
        sub=size==v;count=sub.sum()
        assert count==comb(n,v)
        shift=100*(np.maximum(d1[sub],d2[sub])-H[0,1])
        r2.append([v,count,count-second[sub].sum(),second[sub].sum(),shift.min(),shift.max()])
    store('counts','kept count first second min_shift max_shift',r2)
    assert joint['count'].sum()==1<<n
    print('All subsets',len(masks),'supports',len(L),len(R),'joint',len(joint),'second',second.sum(),'range',joint['shift'].min(),joint['shift'].max())
    print(joint[joint.delta_Mg<0].sort_values('largest',ascending=False).head(1).to_string(index=False))
if __name__=='__main__':main()
