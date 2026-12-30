"""Outer bounds when the digitized phase fields (or just nominal markers) are retained."""
from round9.w10.rank import *
from round9.w10.ir import proj,solve
from PIL import Image
def plane(h,q,a):
    # Every retained crystal a imposes ||h-z|| <= f ||a-z|| in the q norm.
    dirs,_=cuts(h,q)
    dual=1/q;dn=np.sqrt((dirs**2)@dual-((dirs@dual)**2)/dual.sum())
    C=(h-f*f*a)/(1-f*f)
    radius=f*np.sqrt((h-a)**2@q)/(1-f*f)
    vals=np.min(C@dirs.T+radius[:,None]*dn,axis=0)
    return dirs,vals
def main():
    registration()
    im=np.array(Image.open(J/'Ir1b.png').convert('RGB'))
    v,u=np.where((im[:,:,0]<125)&(im[:,:,1]>100)&(im[:,:,2]>148))
    g=proj(u,v);g=g[(g.min(1)>=0)&(u>=90)&(v<750)]
    assert len(g)==31211
    a=inputs();a=a[a.system==s3];X=a.iloc[:,2:5].values;names=a.formula.to_list()
    model=predict_h_phase(s3,*tables());H=np.array(model['centres']['H']);r=np.array(model['radii']);q=r/r.mean()
    g0=np.array([[.2,.55,.25],[.25,.35,.4],[.4,.35,.25],[.15,.10,.75]])
    t=pd.read_csv(D/'ir_pairs.csv')
    rows=[]
    for field,points in [('labels',g0),('image',g),('plus',np.vstack([g,g0]))]:
        planes=[plane(h,q,np.vstack([np.eye(3),points]))for h in H]
        boxes=np.array([restrict(limits(h),*p)for h,p in zip(H,planes)])
        for n,(i,j) in enumerate(combinations(range(len(X)),2)):
            lo=-100*upper(X[j],X[i],boxes,planes);hi=100*upper(X[i],X[j],boxes,planes)
            repl=t.iloc[n];orig=repl[field]
            assert repl['first']==names[i]and repl.second==names[j]
            assert lo-1e-7<=orig<=hi+1e-7
            typ='+'if lo>1e-8 else '-'if hi< -1e-8 else '0'if max(abs(lo),abs(hi))<1e-8 else '>=0'if lo>=-1e-8 else '<=0'if hi<=1e-8 else '?'
            rows.append([field,len(points),names[i],names[j],orig,lo,hi,typ])
    a=pd.DataFrame(rows,columns='set n first second current lower upper sign'.split())
    emit('ir_additions',a)
    # A post-hoc geometric counterexample only, not a reported compound or model input.
    # Chosen after inspecting the one remaining sign ambiguity in the bounds.
    witness=np.array([.2064,.2700,.5236])
    i=names.index('Ir35Ni30Ta35');j=names.index('Ir40Ni20Ta40')
    examples=[]
    for k,pts in [('old',np.vstack([g,np.eye(3)])),('new',np.vstack([g,np.eye(3),witness]))]:
        z=[];indices=[]
        for h in H:
            y,p,n,wt,it,d=solve(h,pts,q)
            z.append(y);indices.append(n)
        if k=='new':
            assert indices[1]==[len(pts)-1]and len(pts)-1 not in indices[0]
            assert min((pts[:-1]-z[1])**2@q)-d>7e-5
        scores=-100*distance(X,z)
        diff=scores[j]-scores[i]
        assert diff<-.12 if k=='old'else diff>.012
        examples.append([k,*z[0],*z[1],scores[i],scores[j],diff])
    emit('ir_hypothesis',pd.DataFrame(examples,columns='model Ir1 Ni1 Ta1 Ir2 Ni2 Ta2 S35 S40 diff'.split()))
    print(a.groupby(['set','sign']).size())
    print(a[(a['first']=='Ir35Ni25Ta40')&(a.second=='Ir33Ni28Ta39')].to_string(index=False))
if __name__=='__main__':main()
