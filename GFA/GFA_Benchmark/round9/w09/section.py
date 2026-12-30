"""Co-Ni-Ta, two independent fixed-temperature maps, no target labels.
A nearest-point certificate for complete curves, tested against the discrete code.
All distances in atomic fractions unless multiplied by 100.
"""
from round9.w09.plan import *
from branch_H.method.hphase import predict_h_phase,score_compositions
from gfa_bench.predict import tables
from round9.w03.yb import direct
from round9.w07.plane import intersect
from PIL import Image
from itertools import combinations
C=['x'+v for v in E];UV=['x_px','y_px']
def groups(b):
    return {k:u.sort_values('index')[C].values for k,u in b.groupby('phase',sort=False)}
def matrix(b):
    verts=b[b.kind=='vertex']
    M=np.array([verts.sort_values(v).iloc[-1][UV].values for v in C],float)
    assert M.shape==(3,2)
    return M,np.linalg.inv(np.column_stack([M,np.ones(3)]))
def mass(t):
    assert np.max(abs(t.sum(axis=1)-1))<1.1e-9 and t.min()>-1e-10
    return t/t.sum(axis=1,keepdims=True)
def inside(x,g):
    a,b=g[:,:2].T;c,d=np.roll(g[:,:2],-1,axis=0).T
    y,z=x[:2];cross=(b>z)!=(d>z)
    return bool(np.sum(y<a[cross]+(z-b[cross])*(c-a)[cross]/(d-b)[cross])%2)
def nearest(x,G,q):
    opt=[]
    for name,A0 in G.items():
        a=mass(A0);b=np.roll(a,-1,axis=0)
        v=b-a;den=v**2@q
        assert min(den)>1e-15
        t=np.clip(((x-a)*v@q)/den,0.,1.)
        p=a+v*t[:,None]
        d=(p-x)**2@q;k=d.argmin()
        opt.append((float(d[k]),name,int(k),float(t[k]),p[k],inside(x,a)))
    return sorted(opt,key=lambda w:w[0])
def grid(G,n):
    start=np.vstack(list(G.values()));end=np.vstack([np.roll(v,-1,axis=0)for v in G.values()])
    return mass((start[:,None,:]+(end-start)[:,None,:]*np.arange(n)[None,:,None]/n).reshape(-1,3))
def certify(h,q,G):
    first=nearest(h,G,q);P0=first[0][4];z=(h-f*P0)/(1-f)
    again=nearest(z,G,q)
    assert not any(w[5]for w in first+again)and min(z)>0
    assert first[0][1]=='mu' and again[0][1]=='mu'
    assert np.max(abs(again[0][4]-P0))<2e-10
    assert np.max(abs(h-(1-f)*z-f*P0))<2e-14
    assert abs(first[0][0]-(1-f)**2*again[0][0])<1e-12
    return z,first[0],again
def independent(h,r,g):
    q=r/r.mean();order=((g-h)**2@q).argsort()
    z,p,ix,w=direct(h,g[order],r)
    assert np.max(abs(w@g[order[ix]]-p))<1e-11
    dist=(g-z)**2@q
    assert np.max(abs(dist[order[ix]]-dist.min()))<1e-10
    return z,p,order[ix],w
def score(X,z):
    u=-50*abs(X-z).sum(axis=1)
    assert z[2]>X[:,2].max() and z[1]<X[:,1].min()
    np.testing.assert_allclose(u,-100*np.maximum(X[:,1]-z[1],z[2]-X[:,2]),rtol=0,atol=1e-8)
    return u
def ordercode(u):
    i,j=np.triu_indices(len(u),1);v=u[i]-u[j]
    return np.sign(np.where(abs(v)<1.e-8,0,v)).astype(int)
def check_pixels(b,M,inv,anchor):
    fn=b.source.iloc[0];a=np.asarray(Image.open(A/fn).convert('L'))
    # Independent stripe through upper mu at fixed x. Avoid open circles.
    px=anchor@M;xx=np.arange(1050,1201)
    lo=955;hi=1010;buf=a[lo:hi,xx]
    yy=np.arange(lo,hi)[:,None]
    out=[];z=[]
    for level in (70,120,170):
        mask=buf<level
        # At the darkest cutoff JPEG leaves single-pixel holes. Keep
        # columns with at most two holes inside a narrow single stripe.
        spread=mask.shape[0]-mask.argmax(axis=0)-mask[::-1].argmax(axis=0)
        valid=(spread-mask.sum(axis=0)<=2)&(mask.sum(axis=0)>=5)&(spread<=14)
        assert valid.sum()>=100
        yc=(mask[:,valid]*yy).sum(0)/mask[:,valid].sum(0)
        ym=np.median(yc);counts=mask[:,valid].sum(0)
        out.append([level,int(valid.sum()),np.median(counts),yc.min(),ym,yc.max(),*px,ym-px[1],*([px[0],ym,1]@inv)])
        z.append((level,ym))
    return out,z
def get_models():
    reg=pd.read_csv(A/'polygons.csv')
    assert len(reg)==233 and set(reg.system)=={S}and not reg.duplicated(['T_K','phase','index']).any()
    R0,V=tables()
    m=predict_h_phase(S,R0,V)
    assert m['heats']==[0,-24,-29]and m['radii']==[125.1,124.6,143.]and m['status']['H']=='one_interior'
    h=np.array(m['centres']['H'][0]);r=np.array(m['radii']);q=r/r.mean()
    assert m['details']['H'][0]['status']=='boundary'
    np.testing.assert_allclose(m['details']['H'][0]['at_frac'],[0,.5,.5],rtol=0,atol=1e-12)
    return reg,R0,V,h,r,q
def main():
    register();reg,R0,V,h,r,q=get_models()
    df=reserve();X=df[E].values;u=score(X,h);code=ordercode(u)
    assert (code==0).sum()==4 and len(code)==66
    runs=[];scores=[];pixel=[];checks=[];gaps=[];centres=[];cert=[];proof=[];supports=[]
    def saveone(T,k,z,p):
        s=score(X,z);sgn=ordercode(s);ns=int(sum(sgn!=code));err=max(abs(h-f*p-(1-f)*z))
        assert err<1e-9 and min(p)>-1.e-9
        runs.append([T,k,*p,*z,err,ns,int(sum(sgn==0)),np.max(abs(s-u))])
        for comp,d,x0 in zip(df.formula,s,u):
            scores.append([T,k,comp,x0,d,d-x0])
        return s
    for T,b in reg.groupby('T_K'):
        G=groups(b);M,inv=matrix(b)
        assert len(G)==(10 if T==1375 else 9)
        g=grid(G,1);m=predict_h_phase(S,R0,V,g)
        assert m['status']['H15']=='one_interior' and m['details']['H15'][0]['status']=='boundary'
        z0,p0,idx,w=independent(h,r,g)
        off=m['details']['H15'][1]
        assert off['host']=='Ta' and off['status']=='ok'
        np.testing.assert_allclose(off['at_frac'],z0,atol=1.e-8,rtol=0)
        np.testing.assert_allclose(off['products'],p0,atol=1.e-8,rtol=0)
        for k,v in zip(idx,w):
            row=b.iloc[k]
            supports.append([T,'discrete',row.phase,row['index'],v,*g[k]])
        s=saveone(T,'discrete',z0,p0)
        np.testing.assert_allclose(s,score_compositions(X,m,elements=S)['H15'],atol=1e-7,rtol=0)
        for key0 in ['H','H15']:
            for rec in m['details'][key0]:
                centres.append([T,key0,rec['host'],rec['status'],*rec['at_frac']])
        z,detail,other=certify(h,q,G);dist,name,ix,t,p,outside=detail
        assert ix==1 and .1<t<.9
        for idx,w in [(ix,1-t),(ix+1,t)]:
            supports.append([T,'segment',name,idx,w,*G[name][idx]])
        saveone(T,'segment',z,p)
        for margin,phase,ii,uu,pt,ins in other:gaps.append([T,phase,ii,uu,*pt,margin,margin-other[0][0],int(ins)])
        for n in [1,2,4,8,16,32,64,128,256]:
            nodes=grid(G,n);zn,pn,idx,w=independent(h,r,nodes);vn=score(X,zn)
            checks.append([T,n,len(nodes),*zn,max(abs(zn-z)),max(abs(vn-score(X,z))),int(sum(ordercode(vn)!=code)),len(w),max(abs(h-(1-f)*zn-f*pn))])
        # Coherent normal offsets to both endpoints of the active edge.
        a,b1=G['mu'][1:3]@M;v=b1-a;normal=np.array([-v[1],v[0]])/np.linalg.norm(v)
        def offset(k,v):
            U={name:points.copy()for name,points in G.items()}
            U['mu'][1:3]=mass(np.column_stack((np.array([a,b1])+v,np.ones(2)))@inv)
            zz,info,ot=certify(h,q,U)
            assert info[2]==1
            saveone(T,k,zz,info[4])
        for shift in [-2,-1,1,2]:offset('offset_%+d'%shift,shift*normal)
        readings,lines=check_pixels(b,M,inv,p)
        pixel.extend([[T,*v]for v in readings])
        for level,ym in lines:
            offset('ink_%d'%level,np.array([[0,ym-a[1]],[0,ym-b1[1]]]))
        # Only actual boundary points needed in a finite-set extension check.
        a0=mass(G['mu'][:5])
        for tag,d0 in [('vertices',a0),('vertices_and_projection',np.vstack([a0,p]))]:
            y=np.vstack([np.eye(3),d0])
            Z,pp,slack=intersect(h,q,y)
            ii=Z[:,0].argmin();point=np.maximum(pp[ii],0);point/=point.sum()
            # Do not call an arbitrary point an observed phase, verify against all vertices.
            trial=np.vstack((g,point)) if tag=='vertices'else np.vstack((g,p,point))
            zz,*_=independent(h,r,trial)
            np.testing.assert_allclose(zz,Z[ii],atol=1e-9,rtol=0)
            proof.append([T,tag,*point,*zz,int(sum(ordercode(score(X,zz))!=code)),Z[:,0].max(),'formal witness only'])
        # Ellipse bound from one mandatory phase p, relaxed for displacement.
        k=q+1/(sum(1/q)-1/q)
        scale=np.linalg.norm(inv[:2,:]*np.sqrt(q),ord=2)
        centre=(h-f*f*p)/(1-f*f)
        width=f/(1-f*f)*np.sqrt(((h-p)**2@q)/k)
        L=f/(1-f)*scale/np.sqrt(k)
        radius=min((centre[0]-width[0]-.20)/L[0],(.22-centre[0]-width[0])/L[0],(centre[2]-width[2]-X[:,2].max())/L[2],(X[:,1].min()-centre[1]-width[1])/L[1])
        assert radius>2
        for e in [0,1,2]:
            lo=centre-width-e*L;hi=centre+width+e*L
            assert lo[0]>.20 and hi[0]<.22 and lo[2]>X[:,2].max()and hi[1]<X[:,1].min()
            cert.append([T,e,scale,*p,*lo,*hi,radius])
    def dump(n,fields,rows):
        tab=pd.DataFrame(rows,columns=fields.split())
        emit(n,tab)
        return tab
    summary=dump('runs','T_K case pCo pNi pTa zCo zNi zTa balance changed ties max_delta_H',runs)
    dump('predictions','T_K case formula H H15 shift',scores)
    dump('support','T_K case phase node weight Co Ni Ta',supports)
    dump('branches','T_K model host status xCo xNi xTa',centres)
    dump('gaps','T_K phase start t pCo pNi pTa D excess inside',gaps)
    dump('ink','T_K cut n_columns width min median max x y dy xCo xNi xTa',pixel)
    p0=dump('mesh','T_K n count zCo zNi zTa max_dx max_dscore changed n_active balance',checks)
    c=dump('limits','T_K pixels norm pCo pNi pTa Co_min Ni_min Ta_min Co_max Ni_max Ta_max guaranteed_below_px',cert)
    w=dump('extensions','T_K mandatory pCo pNi pTa zCo zNi zTa changed Co_max status',proof)
    print(summary[summary['case'].isin(['discrete','segment','ink_120'])].round(7).to_string(index=False))
    print(c[c.pixels==2].round(7).to_string(index=False))
    print(w[['T_K','mandatory','zCo','changed']].to_string(index=False))
    print('Mesh',p0[p0.n==256][['T_K','max_dscore','changed']].to_numpy(),'max changes',summary.changed.max())
    assert len(summary)==18 and summary.changed.sum()==0 and p0.changed.sum()==0
if __name__=='__main__':main()
