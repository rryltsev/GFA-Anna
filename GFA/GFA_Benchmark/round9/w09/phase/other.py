"""Trace mu and Ta2 on three independent maps. Fitted curves and reported phase markers are kept separate."""
import csv
import os
from pathlib import Path
from PIL import Image
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(root)
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
def save(p,header,rows):
    with (root/p).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)

# Guide nodes for locating the distinct printed strokes; the returned boundary is fitted to the raster.
meta={
    1473:('largeS0966979518311439-15.jpg',(118,1558,1342,838,97),
          [(3,[(606,499),(831,480),(1048,462)]),(3,[(587,528),(830,515),(1069,496)]),
           (2,[(496,688),(852,662),(1152,641)]),(8,[(456,758),(615,765),(864,770),(973,768),(1040,761),(1080,752),(1140,728),(1187,696)])]),
    1173:('largeS0966979517306283-10.jpg',(228,1621,1277,924,80),
          [(3,[(713,443),(923,452),(1147,456)]),(3,[(700,468),(936,481),(1167,480)]),
           (4,[(593,654),(800,655),(1000,651),(1251,646)]),(4,[(565,700),(930,712),(1281,698)])]),
    1073:('largeS0966979517306283-11.jpg',(234,1613,2499,924,1316),
          [(3,[(719,1674),(926,1683),(1138,1688)]),(3,[(700,1698),(936,1712),(1152,1710)]),
           (4,[(598,1880),(803,1882),(987,1879),(1243,1872)]),(4,[(569,1928),(930,1941),(1274,1927)])])}

def calibrate(A,t,seed):
    x0,x1,y0,xt,yt=seed
    Z=A.astype(float)
    weights=1-Z.mean(axis=2)/255 if t==1473 else np.maximum(Z[:,:,2]-Z[:,:,0],0)/255
    y=np.arange(y0-7,y0+8)
    w=weights[y,x0+30:x1-30].sum(axis=1)
    w[w<.15*w.max()]=0
    y0=float(w@y/w.sum())
    eq=[]
    for end in [x0,x1]:
        s=(end-xt)/(y0-yt); b=end-s*y0
        rows=np.arange(yt+25,int(y0-18))
        for _ in range(8):
            cols=np.rint(rows[:,None]*s+b).astype(int)+np.arange(-8,9)
            w=weights[rows[:,None],cols]
            mass=w.sum(axis=1)
            nearest=(w*cols).sum(axis=1)/np.maximum(mass,1)
            keep=(mass>1.7)&(mass<6.9)&(np.abs(nearest-(s*rows+b))<2.9)
            s,b=np.polyfit(rows[keep],nearest[keep],1)
        eq.append((s,b))
    yT=(eq[1][1]-eq[0][1])/(eq[0][0]-eq[1][0])
    xL,xR=(s*y0+b for s,b in eq)
    xT=eq[0][0]*yT+eq[0][1]
    return xL,xR,y0,xT,yT

def trace(A,t,deg,guide):
    gx,gy=np.array(guide).T
    predicted=PchipInterpolator(gx,gy)
    pts=[]
    for x in range(gx[0]+4,gx[-1]-3):
        mid=round(float(predicted(x)));ys=np.arange(mid-10,mid+11)
        z=A[ys,x,:].max(axis=1)
        for a,b in np.flatnonzero(np.diff((z<113).astype(int),prepend=0,append=0)).reshape(-1,2):
            if not(2<=b-a<=(6 if t==1473 else 8)):continue
            if a==0 or b==len(ys):continue
            y=(ys[a]+ys[b-1])/2
            pts.append((x,y,b-a))
    X,Y,W=np.array(pts).T
    keep=abs(Y-predicted(X))<7
    for _ in range(6):
        fit=np.polynomial.Chebyshev.fit(X[keep],Y[keep],deg)
        res=abs(Y-fit(X))
        keep=res<max(.96,np.median(res[keep])*4.5)
    return fit, X[keep], Y[keep], W[keep],res[keep]

def fractions(x,y):
    ta=(y0-y)/(y0-yT)
    ni=(x-xL-(xT-xL)*ta)/(xR-xL)
    co=1-ni-ta
    return np.where(np.abs([co,ni,ta])<1e-11,0,[co,ni,ta])
def intersect(poly,side,x):
    return brentq(lambda x:x-side-(xT-side)*(y0-poly(x))/(y0-yT),x-25,x+25)
def secant(poly):
    return brentq(lambda x:fractions(x,poly(x))[1]-fractions(x,poly(x))[0]-.02,xL,xR)
rows=[];metrics=[];dots=[];reference=[];example=[]
for t,(name,seed,guides) in meta.items():
    image=np.array(Image.open(root/name).convert('RGB'))
    xL,xR,y0,xT,yT=calibrate(image,t,seed)
    reference.append([t,name,xL,xR,y0,xT,yT])
    print(t,'vertices',*[round(k,2) for k in (xL,xR,y0,xT,yT)])
    assert np.max(np.abs(np.array([xL,xR,y0,xT,yT])-seed))<6
    fig,ax=plt.subplots(figsize=(12,5.5));ax.imshow(image)
    ax.set_xlim(xL+266,xR-266);ax.set_ylim(guides[3][1][0][1]+100,guides[0][1][0][1]-100)
    ax.set_title(f'{t} K. Black stroke fit. Gold dots: sampled outlines; blue and orange: fitted boundaries.')
    for phase,indices in [('Ta2',[0,1]),('mu',[2,3])]:
        paths=[]
        for index in indices:
            direction=('upper','lower')[index%2]
            deg,guide=guides[index]
            poly,xx,yy,ww,err=trace(image,t,deg,guide)
            xl,xr=intersect(poly,xL,guide[0][0]),intersect(poly,xR,guide[-1][0])
            assert len(xx)>100 and xl<xr
            xe=secant(poly)
            nodeX=np.sort(np.r_[np.linspace(xl,xr,24),xe])
            nodeY=poly(nodeX)
            denseX=np.linspace(xl,xr,400)
            interp_error=float(np.max(abs(np.interp(denseX,nodeX,nodeY)-poly(denseX))))
            trace_bin=(min(xx),max(xx))
            r=fractions(xe,poly(xe))
            cov=np.sum(np.abs(xx-xe)<50)
            assert abs(r[1]-r[0]-.02)<1e-9
            metrics.append([t,phase,direction,deg,len(xx),*trace_bin,float(np.median(ww)),float(np.median(err)),float(np.max(err)),interp_error,xe,float(poly(xe)),*r,cov])
            print(phase,direction,len(xx),'xCo xNi xTa (%) at XNi-XCo=.02',np.round(r*100,4),'stroke width',np.median(ww),'interpolation err px',round(interp_error,2))
            for x,y,w,r0 in zip(xx,yy,ww,err):
                dots.append([t,phase,direction,x,y,w,round(poly(x),4),round(r0,4)])
            color='tab:blue' if phase=='Ta2' else 'tab:orange'
            ax.plot(xx,yy,'.',ms=1.5,color=color)
            ax.plot(denseX,poly(denseX),lw=1.4,color=color)
            ax.scatter(nodeX,nodeY,s=5,color='#e9be44')
            paths.append((nodeX,nodeY))
            if t==1473:
                marks=[
                    [(833,481,'tie-line')],
                    [(757,508,'tie-line'),(945,520,'tie-line')],
                    [(732,654,'tie-line'),(1003,673,'tie-line')],
                    [(616,764,'tie-line'),(863,765,'tie-triangle'),(890,781,'tie-line'),(931,778,'tie-line'),(972,767,'tie-triangle')]][index]
                for x,y,mtype in marks:
                    v=fractions(x,y)
                    example.append([t,phase,direction,mtype,x,y,*v,round(poly(x),3),round((poly(x)-y)*100/(y0-yT),4)])
                    ax.plot(x,y,marker='+',ms=7,color='#da1337')
        combined=[*zip(*paths[0]),*reversed(list(zip(*paths[1])))]
        coords=[]
        for j,(x,y) in enumerate(combined):
            v=fractions(x,y)
            coords.append(v)
            assert min(v)>=0 and abs(sum(v)-1)<1e-8
            rows.append(['Co-Ni-Ta',t,phase,j,*np.round(v,10),round(x,3),round(y,3),'boundary',name])
        print('range Ta (%)',np.round(np.percentile(np.array(coords)[:,2]*100,[0,100]),4))
    fig.tight_layout();fig.savefig(root/f'overlay{t}.png',dpi=99);plt.close(fig)
save('other.csv','system T_K phase index xCo xNi xTa x_px y_px kind source',rows)
save('other_axes.csv','T_K source xCo_px xNi_px y0_px xTa_px yTa_px',reference)
save('other_strokes.csv','T_K phase side x_px center_y_px width_px fit_y_px abs_residual_px',dots)
save('other_fit.csv','T_K phase side degree columns x_min x_max stroke_width median_err max_err interp_err x_at_diff02 y_at_diff02 Co Ni Ta columns_near',metrics)
save('dots1473.csv','T_K phase side symbol x_px y_px Co Ni Ta curve_y_px Ta_above_curve_atpct',example)
