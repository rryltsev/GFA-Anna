"""Trace ONLY the printed CALPHAD equilibrium boundaries from Figs. 6-8, DOI 10.1016/j.calphad.2019.101649."""
import os, csv
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(root)
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
# Initial guides for finding strokes, entered on CalLarge6 or 56% previews of CalLarge7 and CalLarge8.
# The guides are search windows. All final points are based on local raster coordinates.
guide={
1473:(6,(118,1554,1343,836,100),[
    [(598,512),(755,502),(894,485),(1046,463)],
    [(580,544),(650,526),(752,518),(895,509),(1065,496)],
    [(501,682),(727,682),(870,679),(984,669),(1150,645)],
    [(457,757),(484,746),(592,746),(866,755),(930,753),(1018,737),(1106,708),(1168,677)]]),
1375:(7,(65,846,731,455,55),[
    [(326,280),(401,276),(479,266),(571,254)],
    [(317,295),(355,286),(401,282),(484,279),(580,271)],
    [(274,371),(404,372),(485,370),(556,365),(627,354)],
    [(250,411),(264,406),(329,408),(465,413),(509,412),(559,403),(604,384),(636,369)]]),
1200:(7,(1090,1871,731,1480,55),[
    [(1350,280),(1420,277),(1491,271),(1597,256)],
    [(1343,291),(1382,284),(1426,281),(1490,280),(1606,272)],
    [(1299,369),(1444,370),(1519,370),(1581,366),(1652,356)],
    [(1277,406),(1291,405),(1386,411),(1466,415),(1519,414),(1575,404),(1610,391),(1660,368)]]),
1173:(8,(65,846,731,455,55),[
    [(326,280),(386,278),(442,274),(530,263),(573,257)],
    [(319,291),(361,284),(411,281),(477,280),(581,272)],
    [(274,369),(404,370),(487,370),(557,366),(629,356)],
    [(253,406),(267,405),(355,410),(439,415),(489,415),(548,405),(600,384),(635,368)]]),
1073:(8,(1086,1867,732,1476,56),[
    [(1345,281),(1400,279),(1440,278),(1500,272),(1593,259)],
    [(1340,290),(1375,284),(1415,282),(1460,281),(1533,279),(1603,274)],
    [(1295,369),(1440,370),(1535,370),(1584,367),(1649,358)],
    [(1275,405),(1285,404),(1367,412),(1446,417),(1490,417),(1543,411),(1580,401),(1656,368)]])}
def save(name,labels,records):
    with (root/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(labels.split())
        w.writerows(records)
def weighted_center(w,x):
    return np.sum(w*x,axis=-1)/np.maximum(w.sum(axis=-1),.001)
def calibrate(A,seed):
    L,R,Y,T,y=seed
    yi=np.arange(round(Y)-9,round(Y)+10)
    q=1-A[yi,int(L)+45:int(R)-45].astype(float)/255
    weight=q.mean(axis=1)
    weight[weight<.14*weight.max()]=0
    Y=weighted_center(weight,yi)
    defs=[]
    for u in (L,R):
        Z=np.arange(int(y)+32,int(Y)-30)
        sx=(u-T)/(Y-y);X=T+sx*(Z-y)
        for k in range(6):
            Xi=np.rint(X).astype(int)[:,None]+np.arange(-9,10)
            dark=1-A[Z[:,None],Xi]/255
            mass=dark.sum(axis=-1)
            xc=weighted_center(dark,Xi)
            ok=(abs(xc-X)<(4 if k==0 else 1.25))&(mass>2)&(mass<5.5)
            a,b=np.polyfit(Z[ok],xc[ok],1)
            X=a*Z+b
        defs.append([a,b])
        assert ok.sum()>.70*len(Z)
    y=(defs[0][1]-defs[1][1])/(defs[1][0]-defs[0][0])
    L,R=[a*Y+b for a,b in defs]
    T=defs[0][0]*y+defs[0][1]
    return L,R,Y,T,y
def local_fit(nodes,X,Y,h):
    def estimate(u):
        r=(X-u)/h
        w=np.maximum(0,1-abs(r)**3)**3
        sel=w>0
        if sel.sum()<9:
            sel=np.argsort(abs(r))[:15]
            w=np.maximum(.01,np.exp(-.5*r*r))
        x,y,f=r[sel],Y[sel],w[sel]
        # Near binary edges isolated data determine the extrapolated line.
        degree=1 if min(-x.min(),x.max())<.20 else 2
        eta=f.copy()
        for _ in range(3):
            coef=np.polynomial.polynomial.polyfit(x,y,degree,w=np.sqrt(eta))
            err=abs(y-np.polynomial.polynomial.polyval(x,coef))
            eta=f*np.maximum(.005,1-(err/max(.93,np.median(err)*4.5))**2)**2
        return coef[0]
    return np.array([estimate(z) for z in nodes])
def find(A,init,idx):
    xt,yt=init.T
    est=PchipInterpolator(xt,yt)
    X0=round(xt[0])+4
    X1=round(xt[-1])-4
    found=[]
    for x in range(X0,X1+1):
        pred=est(x)
        ranges=np.arange(round(float(pred))-12,round(float(pred))+13)
        black=A[ranges,x]
        for a,b in np.flatnonzero(np.diff((black<127).astype(int),prepend=0,append=0)).reshape(-1,2):
            if not (2<=b-a<=5 and 0<a<b<len(black)):continue
            # Weighted subpixel centre. Reject obvious crossing lines.
            cut=black[a-1:b+1]
            y=weighted_center(np.maximum(0,247-cut.astype(float)),ranges[a-1:b+1])
            if abs(y-pred)<5.4:found.append([x,y,b-a])
    X,Y,W=np.array(found).T
    ref=est
    for ii in range(4):
        keep=abs(Y-ref(X))<([4.2,2.5,1.6,1.45][ii])
        nodes=np.linspace(xt[0]-2,xt[-1]+2,int((xt[-1]-xt[0])/6))
        pred=local_fit(nodes,X[keep],Y[keep],25 if ii==0 else 20)
        ref=PchipInterpolator(nodes,pred)
    keep=abs(Y-ref(X))<1.45
    assert keep.sum()>.8*(X1-X0)
    assert np.max(np.diff(X[keep]))<27
    return ref,X[keep],Y[keep],W[keep]
def fractions(x,y):
    ta=(Y-y)/(Y-yT)
    ni=(x-(1-ta)*L-ta*T)/(R-L)
    co=1-ni-ta
    return np.where(np.abs([co,ni,ta])<1e-10,0,[co,ni,ta])
axes=[]; rows=[]; fits=[]; points=[]
for t,(n,seed,g) in guide.items():
    source='CalLarge%d.jpg'%n
    A=np.asarray(Image.open(root/source).convert('L'))
    scale=1. if n==6 else .56
    seed=np.array(seed,dtype=float)/scale
    cal=calibrate(A,seed)
    assert np.max(abs(np.array(cal)-seed))<5
    axes.append([t,source,*cal])
    L,R,Y,T,yT=cal
    print('axes',t,np.round(cal,2),flush=True)
    fig,ax=plt.subplots(figsize=(13,5.6))
    ax.imshow(A,cmap='gray',vmin=0,vmax=255)
    for phase,indices in [('Ta2',(0,1)),('mu',(2,3))]:
        allpts=[];bands=[]
        for i in indices:
            side='lower' if i%2 else 'upper'
            init=np.array(g[i],dtype=float)/scale
            fn,xx,yy,ww=find(A,init,i)
            lo,hi=[brentq(lambda x:x-u-(T-u)*(Y-fn(x))/(Y-yT),init[j,0]-8,init[j,0]+8) for j,u in ((0,L),(-1,R))]
            sec=brentq(lambda x:fractions(x,fn(x))[1]-fractions(x,fn(x))[0]-.02,lo,hi)
            # Keep exactly 25 nodes, including exact section xNi-xCo=0.02, and refine around large departures.
            xn=np.sort(np.r_[np.linspace(lo,hi,12),sec])
            dense=np.linspace(lo,hi,2001)
            while len(xn)<25:
                rel=abs(fn(dense)-np.interp(dense,xn,fn(xn)))
                xn=np.sort(np.r_[xn,dense[np.argmax(rel)]])
            yn=fn(xn)
            bands.append((lo,hi,fn,xn,yn))
            X=dense
            approx=np.max(abs(fn(X)-np.interp(X,xn,yn)))
            errs=abs(fn(xx)-yy)
            v=fractions(sec,fn(sec))
            near=abs(xx-sec)<50
            print(phase,side,len(xx),'Ta at line',round(100*v[2],4),'px residual/interp',np.round([np.median(errs),approx],3),flush=True)
            assert np.sum(near)>=64
            assert abs(v[1]-v[0]-.02)<1e-10
            fits.append([t,phase,side,len(xx),xx.min(),xx.max(),np.median(ww),np.median(errs),max(errs),approx,sec,fn(sec),*v,near.sum()])
            points.extend([[t,phase,side,x,y,w,yh,e] for x,y,w,yh,e in zip(xx,yy,ww,fn(xx),errs)])
            allpts.extend(zip(xn,yn) if side=='upper' else reversed(list(zip(xn,yn))))
            ax.plot(xx,yy,'.',ms=1.7,color='#ffb000')
            ax.plot(X,fn(X),lw=.7,color='C'+str(i))
            ax.plot(xn,yn,'o',ms=3.4,mfc='none',mec='C'+str(i))
        X=np.linspace(max(b[0] for b in bands),min(b[1] for b in bands),600)
        spacing=bands[1][2](X)-bands[0][2](X)
        print('minimum raster separation',round(spacing.min(),2),'px',flush=True)
        assert np.min(spacing)>2.5
        for j,(x,y) in enumerate(allpts):
            v=fractions(x,y)
            assert min(v)>=0 and abs(sum(v)-1)<1e-9
            rows.append(['Co-Ni-Ta',t,phase,j,*np.round(v,10),round(x,3),round(y,3),'boundary',source])
    ax.set_title(f'Co-Ni-Ta {t} K. CALPHAD 10.1016/j.calphad.2019.101649 Fig. {n}. Boundaries only.')
    ax.set_xlim(T-405,T+405)
    ax.set_ylim((Y+yT)/2+80,(Y+yT)/2-275)
    fig.tight_layout()
    fig.savefig(root/f'cal_overlay{t}.png',dpi=95)
    plt.close(fig)
save('cal_axes.csv','T_K source xCo_px xNi_px y0_px xTa_px yTa_px',axes)
save('cal_fit.csv','T_K phase side columns x_min x_max stroke_width median_err max_err interp_err x_at_diff02 y_at_diff02 Co Ni Ta columns_near',fits)
save('cal_strokes.csv','T_K phase side x_px center_y_px width_px fit_y_px abs_residual_px',points)
save('cal.csv','system T_K phase index xCo xNi xTa x_px y_px kind source',rows)
