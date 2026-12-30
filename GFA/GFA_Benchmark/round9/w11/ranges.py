"""H15 sensitivity conditional on a historical map. No use of the GFA surface for reading phases."""
from round9.w11.plan import *
from PIL import Image
from scipy import ndimage as nd
from itertools import combinations
def positions():
    im=np.asarray(Image.open(U/'supp/Ir1b.png')).astype(float)
    mask=(im[:,:,0]<125)&(im[:,:,1]>100)&(im[:,:,2]>148)
    mask[:,:90]=0;mask[750:]=0
    L,N=nd.label(mask,np.ones((3,3)))
    a=np.flatnonzero(np.bincount(L.ravel())[1:]>20)+1
    assert len(a)==14
    zz=np.zeros_like(L)
    for j,k in enumerate(a,1):zz[L==k]=j
    v,u=np.where(zz)
    pts=proj(u,v)
    good=pts.min(1)>=0
    return pts[good],zz[v[good],u[good]],zz
def check(pos,n,z,regions):
    assert len(pos)==31211
    out=[]
    hist=pd.read_csv(U/'ir_regions.csv').query("case=='base'").set_index('id')
    for r in regions.itertuples():
        i=r.w10_id
        y=pos[n==i]
        p=z.get(i)
        if i:
            assert (len(y)==hist.loc[i,'count']) and max(abs(y.mean(0)-hist.loc[i,['Ir','Ni','Ta']].astype(float).values))<1e-10
        for j,e in enumerate(('Ir','Ni','Ta')):
            lo=getattr(r,'lo'+e);hi=getattr(r,'hi'+e)
            a,b=(y[:,j].min(),y[:,j].max())if len(y)else(np.nan,np.nan)
            excess=max(lo-a,b-hi,0.)if np.isfinite(lo)and i else np.nan
            nom=p[j]if p is not None else np.nan
            mismatch=max(lo-nom,nom-hi,0.)if np.isfinite(lo)and p is not None else np.nan
            vv=[lo,hi,a,b,nom,excess,mismatch]
            out.append([i,r.phase,e]+[str(round(100*v,10))if np.isfinite(v)else ''for v in vv])
    return tab('Ir_compare','id phase element low_text high_text low_fig high_fig nominal fig_outside_pp nominal_outside_pp',out)
def closest(tr,z,q):
    # z always on chemical simplex. Nearest point in the convex polygon for q.
    x=np.roll(tr,-1,axis=0)-tr
    w=z-tr
    s=x[:,0]*w[:,1]-x[:,1]*w[:,0]
    if s.min()>=-1e-13 or s.max()<=1e-13:return z
    t=np.clip(((w*x)@q)/(x*x@q),0,1)
    y=tr+x*t[:,None]
    return y[np.argmin((y-z)**2@q)]
def add_polygons(H,q,pts,ids,pg):
    # Column generation. Exact edge projection bounds any residual advantage of omitted points.
    for r in range(25):
        ok=np.sort(np.unique(pts.round(10),axis=0,return_index=True)[1])
        pts,ids=pts[ok],ids[ok]
        sol=test(H,q,pts)
        gaps=[0.]
        for z,_,_,_,_,v in sol:
            for k,tri in pg.items():
                x=closest(tri,z,q)
                gap=v-(x-z)**2@q
                gaps.append(gap)
                if gap>2e-10:
                    pts=np.vstack([pts,x]);ids=np.r_[ids,k+200]
        if max(gaps)<=2e-10:return pts,ids,sol,r,max(gaps)
    raise AssertionError
def perturb(L,mode,N):
    m=L==9
    if mode=='dilate':v,u=np.where(nd.distance_transform_edt(~m)<=N)
    elif mode=='erode':v,u=np.where(nd.distance_transform_edt(m)>N)
    else:
        v,u=np.where(m);du,dv=dict(up=(0,-1),down=(0,1),right=(1,0),left=(-1,0))[mode]
        u+=du*N;v+=dv*N
    x=proj(u,v)
    return x[(x.min(1)>=0)&(x[:,1]<=.3)]
def main():
    prereg()
    a=pd.read_csv(U/'inputs.csv');a=a[a.system==s1];X=a[['x1','x2','x3']].values;names=list(a.formula)
    H,q=model(s1)
    pos,n,L=positions()
    regions=pd.read_csv(A/'Ir_ranges.csv')
    z={}
    for rr in pd.read_csv(A/'Ir_points.csv').itertuples():
        t=parse(rr.formula);x=np.array([t.get(e,0.)for e in s1.split('-')])/sum(t.values())
        assert max(abs(x-[rr.xIr,rr.xNi,rr.xTa]))<1e-9
        z[rr.w10_id]=x
    check(pos,n,z,regions)
    pg=pd.read_csv(A/'Ir_sensitivity.csv')
    base=np.eye(3);output=[];support=[];predict=[];comparisons={}
    def case(name,omit=(),supp=(),replace=None,polys=None):
        take=~np.isin(n,list(omit))
        pts=np.vstack([base,pos[take]]);ids=np.r_[[-1,-2,-3],n[take]]
        for i in supp:
            pts=np.vstack((pts,z[i]));ids=np.r_[ids,100+i]
        if replace is not None:
            pts=np.vstack((pts,replace));ids=np.r_[ids,np.full(len(replace),9)]
        polys=polys or {}
        pts,ids,sol,it,eps=add_polygons(H,q,pts,ids,polys)
        ZZ=np.array([r[0]for r in sol])
        ss=-100*distance(X,ZZ)
        j=names.index('Ir35Ni30Ta35');k=names.index('Ir40Ni20Ta40')
        gap=ss[k]-ss[j]
        nextgap=ss[names.index('Ir33Ni28Ta39')]-ss[names.index('Ir35Ni25Ta40')]
        baseline=ss if not comparisons else comparisons['map']
        delta=np.array([ss[k]-ss[j]for j,k in combinations(range(len(ss)),2)])
        orig=np.array([baseline[k]-baseline[j]for j,k in combinations(range(len(ss)),2)])
        changed=sum((abs(orig)>1e-8)&(abs(delta)>1e-8)&(orig*delta<0))
        ties=sum(abs(delta)<=1e-8)
        output.append([name,len(pts),it,eps,*ZZ.ravel(),gap,nextgap,changed,ties,max(abs(baseline-ss))])
        if name=='map':
            a=pd.read_csv(U/'ir_scores.csv').query("case=='base'")
            assert list(a.formula)==names and max(abs(ss-a.score.values))<1e-9
        if name.startswith('m9_')or name=='map':
            assert abs(gap-100*(.25-ZZ[1,1]))<1e-8
        if name in ['formula','formula+0']:
            m=predict_h_phase(s1,*tables(),pts[3:])
            assert max(abs(ss-score_compositions(X,m,elements=s1)['H15']))<1e-8
        for h,(zz,y,ii,wt,r,v)in enumerate(sol,1):
            for j,ww in zip(ii,wt):
                support.append([name,h,*zz,*y,int(ids[j]),*pts[j],ww,r,v])
        for nm,s in zip(names,ss):predict.append([name,nm,s])
        comparisons[name]=ss
    case('map')
    full=[i for i in z if i not in (14,0)]
    for more,suf in [(full,''),(full+[0],'+0')]:
        case('formula'+suf,range(1,15),more)
        case('map+formula'+suf,(),more)
    case('map+0',(),[0])
    for j in range(1,15):
        case('drop'+str(j),[j])
        if j in full:case('nom'+str(j),[j],[j])
    for pad in (0,1,2):
        poly={j:pg.loc[(pg.pad_pp==pad)&(pg.w10_id==j),['xIr','xNi','xTa']].values for j in (4,10)}
        for fields in [[4],[10],[4,10]]:
            s='_'.join(map(str,fields))
            part={j:poly[j]for j in fields}
            case(f'outer{s}_pad{pad}',fields,polys=part)
            case(f'plus{s}_pad{pad}',polys=part)
        case(f'outer4_10_formula_pad{pad}',range(1,15),[k for k in full if k not in (4,10)],polys=poly)
    for mode in ('up','down','left','right','dilate','erode'):
        for i in range(1,6):case(f'm9_{mode}{i}',[9],replace=perturb(L,mode,i))
    tab('Ir_results','case n iterations gap zIr1 zNi1 zTa1 zIr2 zNi2 zTa2 S40_minus_S35 S33_minus_S35_25 reversal_vs_map ties max_score_change',output)
    tab('Ir_support','case centre zIr zNi zTa pIr pNi pTa id Ir Ni Ta weight steps loss',support)
    tab('Ir_scores','case formula score',predict)
    print('Ir-Ni-Ta',len(output),len(support),len(predict))
if __name__=='__main__':main()
