"""Read chemical fields, never assembly triangles or the compositional glass-library map."""
from round9.w10.plan import *
from round9.w03.yb import direct
from round9.w10.rank import distance
from PIL import Image
from scipy.ndimage import label,find_objects
from itertools import combinations
def proj(u,v,x0=125,x1=797,y0=732,y1=152):
    b=(y0-v)/(y0-y1);a=(u-x0)/(x1-x0)-.5*b
    return np.array([a,b,1-a-b]).T
def solve(h,pts,q):
    indexes=[]
    z=h.copy()
    for k in range(40):
        value=(pts-z)**2@q
        j=int(np.argmin(value))
        if indexes and min(value[indexes])-value[j]<1e-11 and max(value[active])-value[j]<1e-11:
            assert max(abs((1-f)*z+f*p-h))<1e-11 and min(z)>0
            return z,p,active,wt,k,value.min()
        assert j not in indexes
        indexes=[j]+indexes
        z,p,n,wt=direct(h,pts[indexes],q)
        active=[indexes[i]for i in n]
    raise AssertionError
def main():
    registration()
    a=inputs();a=a[a.system==s3];X=a.iloc[:,2:5].values;names=a.formula.to_list()
    labels={4:'Ir4Ni11Ta5',6:'Ir5Ni7Ta8',7:'Ir8Ni7Ta5',10:'Ir0.6Ni0.4Ta3'}
    def frac(s):
        x=parse(s);return [x[k]/sum(x.values())for k in s3.split('-')]
    g=np.array([frac(u)for u in labels.values()])
    model=predict_h_phase(s3,*tables(),g);H=np.array(model['centres']['H']);r=np.array(model['radii']);q=r/r.mean()
    im=np.asarray(Image.open(J/'Ir1b.png'),dtype=float)
    rows=[];checks=[];preds=[];all_scores={}
    cases=[('base',125,125,797,732,152),('blue90',90,125,797,732,152),('blue150',150,125,797,732,152),
           ('contract',125,126,796,731,153),('expand',125,124,798,733,151)]
    for key0,thresh,*axes in cases:
        mask=(im[:,:,0]<thresh)&(im[:,:,1]>100)&(im[:,:,2]>148)
        mask[:,:90]=0;mask[750:]=0
        L,N=label(mask,np.ones((3,3)))
        accepted=[]
        for k,(y,x) in enumerate(find_objects(L),1):
            ix,iy=np.where(L==k)
            if len(ix)>20:accepted.append(k)
        assert len(accepted)==14,(key0,len(accepted))
        # Reassign groups by position in each variant.
        v,u=np.where(np.isin(L,accepted));g0=np.array([accepted.index(k)+1 for k in L[v,u]])
        z=proj(u,v,*axes)
        ok=z.min(1)>=0
        u,v,g0,z=u[ok],v[ok],g0[ok],z[ok]
        assert set(g0)==set(range(1,15))
        for k in range(1,15):
            sel=g0==k;group=z[sel]
            dd=-1.
            if k in labels:
                point=np.array(frac(labels[k]))
                dd=float(100*np.min(abs(group-point).max(1)))
                assert dd<6
            rows.append([key0,k,labels.get(k,''),len(group),np.mean(u[sel]),np.mean(v[sel]),*group.mean(0),*group.min(0),*group.max(0),dd])
        cases0=[(key0,z,g0),(key0+'+labels',np.vstack([z,g]),np.r_[g0,np.array(list(labels.keys()))+100])]
        if key0=='base':
            cases0+=[('labels',g,np.array(list(labels.keys()))+100)]

        for case,pts,ids in cases0:
            pts=np.vstack([np.eye(3),pts]);ids=np.r_[[-1,-2,-3],ids]
            centers=[]
            for j,h in enumerate(H):
                y,p,n,wt,it,L0=solve(h,pts,q)
                if case=='labels':assert max(abs(y-model['centres']['H15'][j]))<1e-8
                for idx,wgt in zip(n,wt):
                    checks.append([case,j+1,*y,*p,int(ids[idx]),*pts[idx],wgt,it,L0])
                centers.append(y)
            score=-100*distance(X,centers)
            if case=='labels':assert max(abs(score-score_compositions(X,model,elements=s3)['H15']))<1e-8
            all_scores[case]=score
            for name,s0 in zip(names,score):preds.append([case,name,s0])
    pairs=[];a=pd.read_csv(D/'envelopes.csv');b=a[(a.system==s3)&(a.set=='vertices')]
    for i,j in combinations(range(len(names)),2):
        val=[s[j]-s[i]for key,s in all_scores.items() if key!='labels']+[all_scores['labels'][j]-all_scores['labels'][i]]
        rec=b[(b['first']==names[i])&(b.second==names[j])].iloc[0]
        assert min(val)>=rec.lower-1e-7 and max(val)<=rec.upper+1e-7
        pairs.append([names[i],names[j],rec.delta_H,rec.sign,val[-1],val[0],val[1],min(val[:-1]),max(val[:-1]),int(min(val)<-1e-8 and max(val)>1e-8)])
    for name,cols,data in [('ir_regions','case id label count xbar ybar Ir Ni Ta minIr minNi minTa maxIr maxNi maxTa min_at',rows),
                           ('ir_support','case centre zIr zNi zTa pIr pNi pTa id Ir Ni Ta weight it loss',checks),
                           ('ir_scores','case formula score',preds),('ir_pairs','first second delta_H sign labels image plus min_image max_image reversal',pairs)]:
        tab=pd.DataFrame(data,columns=cols.split());emit(name,tab)
    print(len(rows),len(checks),len(preds),sum(tab.reversal))
if __name__=='__main__':main()
