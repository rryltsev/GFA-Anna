"""Exact supporting mixtures for all 32,768 subsets of non-element positions. Independent convex-hull cross checks."""
from round9.w13.common import *
from round9.w13.additional import check
from gfa_bench.phys_phases import _hull_calc,redistribute
from round9.w13.physical import score
from round9.w03.yb import direct
F=.15;E=['B','Co','W']
def load():
    m=js(D/'phase_models.json')['h15']
    pts={k:pd.DataFrame(mm[S]['phases'],columns=E,index=mm[S]['phase_names']) for k,mm in m.items()}
    x=m['core'][S]
    r=np.array(x['radii']);h=np.array(x['centres']['H'])
    return pts,r,h,get('predictions').query("system==@S").reset_index(drop=True),fixed().query("system==@S").reset_index(drop=True)
def position(s):
    d=parse(s);return np.array([d.get(k,0)for k in E])/sum(d.values())
def subsets(pure,other,h,q,j):
    # For a given h an optimal mean product p has up to three support points.
    # At zCo=0 use the multiplier of pCo<=hCo/f in the KKT costs.
    n=len(other);t=pd.concat([pure,other]);a=t.values;g=a**2@q
    assert (h[[0,2]]>F).all() and n==15 and len(t)==18
    masks=np.arange(1<<n,dtype=np.int64);which=np.full(len(masks),-1,dtype=int)
    rows=[];solutions=[]
    def bits(ind):return sum(1<<(int(i)-3)for i in ind if i>=3)
    for k in [1,2,3]:
        for idx in itertools.combinations(range(len(a)),k):
            v=a[list(idx)];dif=v[1:]-v[0]
            A=2*F*(dif*q)@dif.T/(1-F)
            b=2*(dif*q)@(h-F*v[0])/(1-F)-g[list(idx[1:])]+g[idx[0]]
            for boundary in [False,True]:
                if boundary and (h[1]>F or k==1 or min(v[:,1])>h[1]/F or max(v[:,1])<h[1]/F):continue
                if boundary:
                    mat=np.block([[A,dif[:,1:2]],[dif[:,1][None,:],np.zeros((1,1))]])
                    rhs=np.r_[b,h[1]/F-v[0,1]]
                else:mat=A;rhs=b
                if len(mat)and np.linalg.matrix_rank(mat,tol=1e-13)<len(mat):continue
                ans=np.linalg.solve(mat,rhs)if len(mat)else np.empty(0)
                w=np.r_[1-ans[:k-1].sum(),ans[:k-1]];lam=ans[-1] if boundary else 0.
                if min(w)<1.e-11 or lam< -1.e-11:continue
                p=w@v;z=(h-F*p)/(1-F)
                if min(z)<-1.e-10 or (not boundary and min(z)<=1.e-8):continue
                if boundary:assert abs(z[1])<1e-10
                cost=(a-z)**2@q+lam*a[:,1]
                lo=cost[idx[0]];gap=max(abs(cost[list(idx)]-lo))
                assert gap<1e-11
                better=np.where(cost<lo-1.e-11)[0]
                if any(better<3):continue
                must=bits(idx);omit=bits(better)
                can=((masks&must)==must)&((masks&omit)==0)
                if not can.any():continue
                if (which[can]>=0).any():
                    for prior in np.unique(which[can]):
                        if prior>=0:assert abs(solutions[prior]-z).max()<1.e-10
                can&=which<0
                if not can.any():continue
                num=len(solutions);which[can]=num;solutions.append(z)
                residual=abs(h-(1-F)*z-F*p).max()
                assert residual<1e-12 and abs(z.sum()-1)<1e-10 and abs(p.sum()-1)<1.e-10
                name='|'.join(t.index[list(idx)])
                rows.append([j,num,name,'|'.join('%.14g'%u for u in w),must,omit,*z,*p,lam,residual,gap,'boundary' if boundary else 'ok',sum(can),int(masks[can][0])])
    assert np.all(which>=0),sum(which<0)
    return np.stack(solutions),which,pd.DataFrame(rows,columns='centre state support weights require_bits reject_bits zB zCo zW pB pCo pW lambda_Co residual gap status n_masks first_mask'.split())
def rankrows(centres,x,y):
    z=score(x,centres)
    assert np.isfinite(z).all()
    i,j=np.where(y[:,None]<y)
    diff=z[j]-z[i]
    hi,eq,need=take(z,2)
    return [len(i),sum(diff>1e-9),sum(abs(diff)<=1e-9),*rank(z,y),sum(hi),sum(eq),int(need),sum(eq&(y==y.max()))]
def combinations(t):
    for a,b,c in itertools.product(['map','omit','W3CoB3'],['nominal','1273K'],['W2B5','W2B3.58','W2B3.60','W2B3.62']):
        v=t.copy()
        if a!='map':v=v.drop(index='W3CoB6')
        if a=='W3CoB3':v.loc[a]=position(a)
        if b!='nominal':
            v=v.drop(index='WCo3')
            for name in ['Co90.9W9.1','Co77.5W22.5']:v.loc[name]=position(name)
        if c!='W2B5':
            v=v.drop(index='W2B5');v.loc[c]=position(c)
        assert len(np.unique(v.values.round(9),axis=0))==len(v)
        yield (a,b,c),v
def dual(t,h,r):
    model=dict(elements=E,phases=t.values.tolist(),radii=r.tolist())
    if len(t)==3:
        q=r/r.mean();model['planes']=[[q[0]-q[2],q[1]-q[2],q[2]]]
    else:_hull_calc(model)
    for u in h:yield redistribute(u,r,model['planes'],f=F)
def main(record=False):
    check();pts,r,h,obs,g=load()
    z=pts['extended'];pure=z.loc[E];other=z.drop(index=E)
    q=r/r.mean();x=g[['x1','x2','x3']].values;y=g.low.values
    keep=~g.formula.isin(['Co63W21B16','Co56W28B16']).values
    assert len(y)==len(obs)==17 and np.all(keep.sum()==15)and len(other)==15
    sols=[subsets(pure,other,u,q,j+1)for j,u in enumerate(h)]
    states=pd.concat([b[2]for b in sols],ignore_index=True)
    save('supports',states,record)
    assert min(sols[0][0].ravel())>1.e-8
    masks=np.arange(1<<len(other),dtype=np.int64)
    def mask(v):return sum(1<<i for i,s in enumerate(other.index)if s in v.index)
    def active(k):return pd.concat([pure,other.iloc[[i for i in range(len(other))if k>>i&1]]])
    core=mask(pts['core']);binary=mask(pts['binary'])
    assert core.bit_count()==12 and binary.bit_count()==8 and mask(z)==32767
    book=pd.DataFrame([[i,1<<i,s,*v,int(s in pts['core'].index),int(s in pts['binary'].index)]for i,(s,v)in enumerate(other.iterrows())],columns='bit mask phase B Co W core binary'.split())
    save('bits',book,record)
    solution=np.stack([a[b]for a,b,_ in sols],axis=1)
    dist=.5*abs(x[None,:,None,:]-solution[:,None,:,:]).sum(3)
    assert min((dist[:,:,1]-dist[:,:,0]).ravel())>1.e-7
    assert abs(np.maximum(x[None,:,2]-solution[:,0,2,None],0)+x[None,:,1]-solution[:,0,1,None]-dist[:,:,0]).max()<1e-10
    def stats(m):
        i,j=np.where(y[m,None]<y[m])
        diff=100*(dist[:,m,0][:,i]-dist[:,m,0][:,j])
        correct=(diff>1e-9).sum(1);ties=(abs(diff)<=1.e-9).sum(1)
        c=(correct+.5*ties)/len(i)
        hit=np.array([top(-100*d,2,y[m]==y[m].max())for d in dist[:,m,0]])
        return correct,ties,c,hit
    ok,ties,c,hit=stats(np.ones(len(x),bool));ok15,t15,c15,h15=stats(keep)
    summary=pd.DataFrame(dict(mask=masks,in_core_only=(masks&~core)==0,all_binary=(masks&binary)==binary,count=[int(t).bit_count()for t in masks],first=sols[0][1],second=sols[1][1],W=solution[:,0,2],gap_Co=(dist[:,:,1]-dist[:,:,0]).min(1),wins=ok,ties=ties,C=c,hit2=hit,wins_15=ok15,ties_15=t15,C_15=c15,hit2_15=h15))
    save('masks',summary,record)
    compact=summary.groupby(['first','second','C','hit2','C_15','hit2_15'],as_index=False).agg(n=('mask','size'),core_only=('in_core_only','sum'),spare=('gap_Co','min'),representative=('mask','min'))
    save('states',compact,record)
    # Verify one independent hull solve for every distinct pair of centres, as well as
    # the three official variants and all individual deletions from the core list.
    specific={'core':core,'binary':binary,'extended':mask(z),'vertices':0}
    for name in other.index:
        k=mask(other.loc[[name]])
        if k&core:specific['without_'+name]=core^k
    du=[]
    for k in sorted(set(specific.values())|set(compact.representative)):
        for j,ans in enumerate(dual(active(k),h,r)):
            assert ans['status'] in ('ok','boundary')
            diff=max(abs(np.array(ans['at_frac'])-solution[k,j]))
            assert diff<1.e-6,(j,k,diff)
            du.append([k,j+1,ans['status'],diff,ans['residual']])
    save('dual',pd.DataFrame(du,columns='mask centre status delta residual'.split()),record)
    sub=[]
    for name,k in specific.items():
        if name in pts:
            assert max(abs(-100*dist[k,:,0]-obs['h15_'+name]))<1e-8
        sub.append([name,k,*solution[k,0],*solution[k,1],c[k],hit[k],c15[k],h15[k]])
    save('removals',pd.DataFrame(sub,columns='variant mask B1 Co1 W1 B2 Co2 W2 C hit2 C15 hit2_15'.split()),record)
    checks=[];scores=[];effects=[];rows=[]
    for case,t in combinations(pts['core']):
        zz=[]
        for j,ans in enumerate(dual(t,h,r)):
            assert ans['status']=='ok'
            order=np.argsort((t.values-ans['at_frac'])**2@q)
            u,p,ind,w=direct(h[j],t.values[order],r);delta=max(abs(u-ans['at_frac']))
            res=max(abs(.85*u+.15*p-h[j]));assert delta<1e-6 and res<1e-11
            zz.append(u)
            checks.append([*case,j+1,'|'.join(t.index[order[ind]]),'|'.join('%.12g'%v for v in w),*u,*p,res,delta])
        v=score(x,zz);rows.append([*case,len(t),*rankrows(zz,x,y),*rank(v[keep],y[keep])])
        for a,b,u in zip(g.formula,y,v):scores.append([*case,a,b,u])
    base='boride CoW epsilon '
    for n,rw,cols in [('alternatives',rows,'phases pairs wins ties C hit2 fixed boundary_slots choose best_at_boundary C15 hit2_15'),('alt_centres',checks,'centre support weights zB zCo zW pB pCo pW residual dual'),('alt_scores',scores,'formula Dmm H15')]:
        save(n,pd.DataFrame(rw,columns=(base+cols).split()),record)
    print('32,768 lists,',len(compact),'distinct pairs of centres. Ranges C',min(c),max(c),'hit2',min(hit),max(hit),'boundary',sum(states.status=='boundary'))
if __name__=='__main__':main('--record'in sys.argv)
