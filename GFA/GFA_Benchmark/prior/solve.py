"""Search for conditional minima of P*Fu/Fv and P*Fv/Fu in ternary systems."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys
from pathlib import Path
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME/'quad'))
from equations import System,Eq,systems,keys,starts,tri,fmt,dist,parse,np,pd
from itertools import product
from concurrent.futures import ProcessPoolExecutor
R=0.00831446261815324
BB=np.array([[1,-1,0],[1,1,-2]])/np.sqrt([[2.],[6.]])
OUT=HOME/'out'
OUT.mkdir(exist_ok=True)
def save(df,file):
    pd.DataFrame(df).to_csv(OUT/(file+'.csv'),index=False,float_format='%.15g',encoding='utf-8-sig')
def load(file):
    return pd.read_csv(OUT/(file+'.csv'))
def paths(o,c,H0,RT):
    # minimum of c1*c2*c3*det(H_uv) on [o,c] for local stability of full regular solution
    # H11=RT(1/c1+1/c3)-8h13 >0 for this data set
    T=np.array([[1,0],[0,1],[-1,-1]])
    a,b,_,d=(T.T@H0@T).ravel()
    def val(t):
        x,y,z=(o+(c-o)*np.asarray(t)[...,None]).T
        return RT**2+RT*(a*x*(z+y)+d*y*(z+x)-2*b*x*y)+(a*d-b*b)*x*y*z
    y=val(np.array([0,1,-1,2.]))
    k2=(y[1]+y[2])/2-y[0];k3=(y[3]-2*y[1]+y[0]-2*k2)/6;k1=y[1]-y[0]-k2-k3
    pts=[0.,1.]+[t.real for t in np.roots([3*k3,2*k2,k1]) if abs(t.imag)<1e-8 and 0<t.real<1]
    return min(val(pts))
def low_stable(hh,c):
    # Put the smallest concentration last so that the stiffest direction
    # contributes only to a single diagonal element in the rotated basis.
    b=BB[:,np.argsort(np.argsort(-c))]
    return np.linalg.eigvalsh(b@hh@b.T)[0]
class Therm(Eq):
    def __init__(self,s,model,k,temp):
        super().__init__(s,'A0',k)
        self.key=model;self.temp=temp
        self.rt=temp*R;self.full=model=='F'
        self.ex=4*s.h
        self.o=(1/s.r)/sum(1/s.r)
        self.base=self.T.T@self.ex@self.T
        self.h0=self.ex+np.diag(self.rt/self.o)
        self.omin=np.linalg.eigvalsh(BB@self.h0@BB.T)[0]
    def fun(self,c):
        p,x,y,xx,xy,yy=self.sys.ingredients(c,self.T)
        i,jj=self.ij
        rt=self.rt
        if self.full:
            n,d=((rt*np.log(c/self.o)+(c-self.o)@self.ex)@self.T).T
            ia,ib,ik=(1/c[:,[i,jj,self.k]]).T
            a=self.base[0,0]+rt*(ia+ik)
            b=self.base[0,1]+rt*ik
            h=self.base[1,1]+rt*(ib+ik)
            u3=rt*ik**2
            ua=u3-rt*ia**2
            vh=u3-rt*ib**2
        else:
            n,d=((c-self.o)@self.h0@self.T).T
            a,b,_,h=(self.T.T@self.h0@self.T).ravel()
            u3=ua=vh=0.
        r=a*d-b*n;l=h*n-b*d
        f=n*d*x+p*r;g=n*d*y+p*l
        j=d*(n*xx+2*a*x)+p*(ua*d-u3*n)
        k=n*(d*yy+2*h*y)+p*(vh*n-u3*d)
        det=a*h-b*b
        u=(b*d+h*n)*x+n*d*xy+r*y+p*(det+u3*(d-n))
        v=(b*n+a*d)*y+n*d*xy+l*x+p*(det+u3*(n-d))
        return f,g,j,u,v,k,p,n,d
    def diag(self,c):
        f,g,j,u,v,k,p,n,d=(a[0] for a in self.fun(c[None]))
        cu,cv=j/d**2,k/n**2
        typ=('min' if min(cu,cv)>0 else 'max' if max(cu,cv)<0 else 'other')
        acc=typ=='min' and p<0 and n*d>0
        z=c-self.o
        uv=z[self.ij]
        tag='+' if max(uv)<0 else ('−' if min(uv)>0 else '*')
        ef=.5*z@self.ex@z
        Fo=self.rt*(c@np.log(c/self.o))+ef
        F2=.5*z@self.h0@z
        hh=self.ex+np.diag(self.rt/c)
        m=low_stable(hh,c)
        path=paths(self.o,c,self.ex,self.rt)
        pole=100*min(abs(w)/np.linalg.norm(BB@((hh if self.full else self.h0)@e)) for w,e in zip((n,d),self.T.T))
        return dict(system=self.sys.s,model=self.key,temp=self.temp,ref=self.sys.el[self.k],mark=self.sys.el[self.k]+tag,at=fmt(c),
           P=p,gamma=n/d,curv_u=cu,curv_v=cv,kind=typ,accepted=int(acc),N=n,D=d,res=max(abs(f),abs(g))/abs(n*d*p),
           approx_pole=pole,Fo=Fo,F2=F2,origin=fmt(self.o),mineig_o=self.omin,mineig_c=m,min_det_w=path,path_ok=int(path>0 and self.omin>0 and m>0),
           x1=c[0],x2=c[1],x3=c[2])
def calc(args):
    s,key,t,mode,dh=args
    m=System(s,dh=dh)
    if mode=='dense':
        rng=np.random.default_rng(1673)
        seeds=np.vstack([tri(90,.436),rng.dirichlet([.40]*3,2400)])
    elif mode=='quick':
        seeds=tri(12,.28)
    else:seeds=starts(20)
    data=[]
    for k in range(3):
        e=Therm(m,key,k,t)
        for c in e.solve(seeds):
            data.append(e.diag(c))
    i=0
    for a in sorted(data,key=lambda x:x['P']):
        if a['accepted']:
            i+=1;a['rank']=i
    return data
def run(ts,mode,filename):
    args=[(s,key,t,mode,None) for s,key,t in product(systems,['F','F2'],ts)]
    with ProcessPoolExecutor(6) as pool:
        df=pd.DataFrame([a for d in pool.map(calc,args) for a in d])
    df=df.sort_values(['temp','system','model','rank','P'])
    save(df,filename)
    z=df[df.accepted==1]
    print(len(df),len(z),z.groupby(['temp','system','model']).size().value_counts())
    print(z[z['rank']==2][['system','model','temp','mark','at','P','mineig_o','mineig_c','path_ok']].round(3).to_string(index=False)[:4500])
if __name__=='__main__':
    if len(sys.argv)==1:run([1300,1600],'main','roots')
    elif sys.argv[1]=='dense':run([1300,1600],'dense','dense')
    elif sys.argv[1]=='scan':run(range(800,2001,100),'main','scan')
