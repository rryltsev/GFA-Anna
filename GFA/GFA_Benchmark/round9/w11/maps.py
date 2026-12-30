"""H15 audit with reconstructed end points. Never read the alloy symbols as products."""
from round9.w11.mapplan import *
from round9.w11.ranges import add_polygons
from round9.w11.sr import coord
from scipy.spatial import ConvexHull
from scipy import ndimage as nd
from PIL import Image
from itertools import combinations
def axis(x,y,l,r,b,v):
    nb=(b-y)/(b-v)
    ni=(x-l)/(r-l)-.5*nb
    return np.array([1-nb-ni,nb,ni])
def detect(p,l,r,b,v,m):
    # White round cores in interior of triangle. Size estimates from downsampled area.
    a=np.asarray(Image.open(d/(p+'.png')).convert('L'))
    L,N=nd.label(a>135)
    seen=set()
    for h,(j,i)in enumerate(nd.find_objects(L),1):
        if not (7<=i.stop-i.start<=10 and 7<=j.stop-j.start<=10):continue
        yy,xx=np.where(L[j,i]==h)
        if not 43<=len(xx)<=60:continue
        x=xx.mean()+i.start;y=yy.mean()+j.start
        if axis(x,y,l,r,b,v).min() >= -.006:seen.add(h)
    markers=[(k,i,j,L[j,i]) for k,z in m.items()for i,j in z]
    assert len(markers)==len(seen) and seen=={h for *_,h in markers},(len(markers),len(seen),seen-{h for *_,h in markers})
    # Independent refinement from original file, use full resolution pixel centres.
    orig=np.asarray(Image.open(d/(p+'.jpg')).convert('L'))
    ky,kx=np.array(orig.shape)/np.array(a.shape)
    LL,_=nd.label(orig>135)
    slices=nd.find_objects(LL)
    labels=set()
    for k,i,j,h in markers:
        s=LL[int(ky*(j+.5)),int(kx*(i+.5))]
        assert s not in labels and s>0;labels.add(s)
        sy,sx=slices[s-1]
        y,x=np.where(LL[sy,sx]==s)
        assert 94<len(y)<187,len(y)
        u=(x.mean()+sx.start+.5)/kx-.5;w=(y.mean()+sy.start+.5)/ky-.5
        err=((u-i)**2+(w-j)**2)**.5
        assert err<2.5,(i,j,u,w)
        m1=axis(i,j,l,r,b,v);m2=axis(u,w,l,r,b,v)
        edge='interior'
        for x0 in [m1,m2]:
            assert x0.min()>-.006
            if x0.min()<.006:
                idx=x0.argmin()
                edge='Co-Nb' if idx==2 else 'Nb-Ni'
                assert idx!=1
                x0[idx]=0;x0[2-idx]=1-x0[1]
        yield k,i,j,u,w,err,edge,m1,m2
def geometry():
    rows=[];support=[];summary=[]
    a=pd.read_csv(R/'Резерв.csv',sep=';');cn='Co-Nb-Ni'
    X=np.array([coord(s,cn)for s in a[a.iloc[:,0]==cn].iloc[:,1]])
    H,q=model(cn)
    for T,(p,l,r,b,v,m)in M.items():
        block=list(detect(p,l,r,b,v,m))
        ix=np.array([list(m).index(t[0])+1 for t in block])
        for i,(k,x,y,u,j,err,edge,x1,x2)in enumerate(block,1):
            rows.append([T,p,i,k,edge,x,y,u,j,err,*x1,*x2,max(abs(x1-x2))*100])
        def calc(mode,pts,ids,poly):
            pts=np.vstack((np.eye(3),pts));ids=np.r_[[-1,-2,-3],ids]
            pts,ids,so,r0,err=add_polygons(H,q,pts,ids,poly)
            z,pp,n,wt,it,L=so[0]
            scores=-100*distance(X,[z])
            assert abs(np.diff(scores)-np.diff(X[:,0])*100).max()<1e-7
            summary.append([T,mode,len(pts),r0,err,*z,*pp,L,*scores])
            for i,v in zip(n,wt):
                k=ids[i]
                phase=list(m)[(k%200)-1]if k>0 else cn.split('-')[-k-1]
                support.append([T,mode,phase,*pts[i],v])
        for field,source in [(-2,'manual'),(-1,'auto')]:
            pts=np.array([x[field]for x in block])
            calc(source,pts,ix,{})
            # Conservative geometric fill of mu. No connection between fields.
            nm=list(m).index('mu')+1
            y=pts[ix==nm];hull=ConvexHull(y[:,:2]);vert=y[hull.vertices]
            calc(source+'_mu_envelope',pts,ix,{nm:vert})
            # For checking mesh convergence, sample a triangulated grid clipped to the hull.
            if source=='auto':
                for k in (250,1000):
                    u,v=np.mgrid[0:k+1,int(np.floor(y[:,1].min()*k)):int(np.ceil(y[:,1].max()*k))+1]
                    yy=np.array([u.ravel(),v.ravel()]).T/k
                    eq=hull.equations
                    mask=(yy@eq[:,:2].T+eq[:,2]).max(1)<=1e-9
                    # Distance is in the two mesh axes. Compare sensitivity to one grid step.
                    # Distance transform on the uniform Co/Nb mesh measures distance outside.
                    dt=nd.distance_transform_edt(~mask.reshape(u.shape))/k
                    assert dt.min()==0
                    assert (dt.ravel()==0).sum()==mask.sum()
                    p3=np.column_stack((yy,1-yy.sum(1)))
                    ok=mask
                    g=p3[ok]
                    calc('mesh'+str(k),np.vstack((pts,g)),np.r_[ix,np.full(len(g),nm)],{})
                    g=p3[(dt.ravel()<=1/k)&(p3.min(1)>=-1e-10)]
                    calc('mesh_dilate'+str(k),np.vstack((pts,g)),np.r_[ix,np.full(len(g),nm)],{})
                calc('omit_mu',pts[ix!=nm],ix[ix!=nm],{})
    t=tab('Co_map','T_K source id phase edge u v u_refined v_refined diff_px Co0 Nb0 Ni0 Co Nb Ni diff_pp',rows)
    tab('Co_map_scores','T_K scenario n extra_steps residual zCo zNb zNi pCo pNb pNi loss S2 S5 S10 S12 S15',summary)
    tab('Co_map_support','T_K scenario phase Co Nb Ni weight',support)
    print('Co map',len(t),max(t.diff_px),max(t.diff_pp))
def boron():
    h,q=model(pr)
    # Existence in source at the stated upper bound, not a positive diameter.
    df=pd.read_csv(w/'w09/Резерв_09.csv',sep=';');src=df[df.iloc[:,0]==pr].iloc[0]
    assert src.iloc[1]=='Fe72Pr6B22'and src.iloc[3]=='<0.5'
    X=coord(src.iloc[1],pr)[None,:]
    rows=[]
    for k in pr.split('-')+P0:
        a=coord(k,pr)
        rows.append([k,*a,70+(979-70)*(a[2]+.5*a[0]),854-786*a[0]])
    tab('Pr_points','phase B Fe Pr u950 v950',rows)
    rec=[];support=[]
    def run(case,names):
        phases=pr.split('-')+names
        pts=np.array([coord(k,pr)for k in phases])
        so=test(h,q,pts);Z=np.array([t[0]for t in so])
        sc=-100*distance(X,Z)[0]
        if names:
            m=predict_h_phase(pr,*tables(),pts[3:])
            assert abs(sc-score_compositions(X,m,elements=pr)['H15'][0])<1e-7
        rec.append([case,len(pts),*Z.ravel(),-100*distance(X,h)[0],sc])
        for j,(z,p,n,wt,it,err)in enumerate(so,1):
            for i,y in zip(n,wt):support.append([case,j,*z,*p,phases[i],y,err])
    run('pure',[]);run('binary',P0[:6]);run('map',P0)
    for k in P0:run('omit_'+k,[v for v in P0 if v!=k])
    for d0 in ['1','1.05','1.10','1.15']:
        run('sensitivity_Pr'+d0,[v.replace('Pr1.1Fe','Pr'+d0+'Fe')for v in P0])
    tab('Pr_scores','case n zB1 zFe1 zPr1 zB2 zFe2 zPr2 H H15',rec)
    tab('Pr_support','case centre zB zFe zPr pB pFe pPr active weight loss',support)
    print('Pr map',len(rec))
def main():
    mapplan();geometry();boron()
if __name__=='__main__':main()
