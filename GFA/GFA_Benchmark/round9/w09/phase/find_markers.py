"""Identify candidate open-circle measurement locations on Shaipov et al. Figs. 13/15 only."""
from pathlib import Path
from PIL import Image
import csv
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.signal import fftconvolve
base=Path(__file__).resolve().parent
for n in (13,15):
    a=np.asarray(Image.open(base/f'ShaLarge{n}.jpg').convert('L'), dtype=float)/255.
    # Circular white centre, dark ring. Additional filters on centre intensity, aspect and position.
    x,y=np.mgrid[-13:14,-13:14]
    r=np.sqrt(x*x+y*y)
    centre=r<8.5
    ring=(r>=10)&(r<=11.75)
    center_mean=fftconvolve(a,centre/centre.sum(),mode='same')
    score=center_mean-fftconvolve(a,ring/ring.sum(),mode='same')
    # Calibration uses outer sides from a neighbour-restricted robust fit below the vertex.
    eq=[]
    for k,sign in [(0,-1),(1,1)]:
        rows=np.arange(255,1844)
        m=sign/np.sqrt(3);q=1162.-m*241
        for _ in range(6):
            pts=np.rint(q+m*rows[:,None]).astype(int)+np.arange(-10,11)
            weights=np.clip(1-a[rows[:,None],pts],0,1)
            totals=weights.sum(axis=1)
            xm=(weights*pts).sum(axis=1)/np.maximum(totals,1)
            good=(totals>6.5)&(totals<14)&(abs(xm-m*rows-q)<5)
            m,q=np.polyfit(rows[good],xm[good],1)
        eq.append((m,q))
    h=np.arange(1840,1856)
    sums=(1-a[h,310:2020]).sum(axis=1)
    y0=np.dot(h,sums)/sums.sum()
    yt=(eq[1][1]-eq[0][1])/(eq[0][0]-eq[1][0])
    co,ni=(m*y0+q for m,q in eq)
    ta=eq[0][0]*yt+eq[0][1]
    print(n,*(round(p,3) for p in [co,ni,y0,ta,yt]))
    cand=[]
    for y,x in zip(*np.where((center_mean>.84)&(score>.29)&(score==maximum_filter(score,size=13)))):
        t=(y0-y)/(y0-yt)
        b=(x-co-(ta-co)*t)/(ni-co)
        c=1-b-t
        if min(t,b,c)<-.005:continue
        cand.append([x,y,round(score[y,x],3),round(c,5),round(b,5),round(t,5)])
    with (base/f'markers{n}.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['x','y','cross_correlation','Co','Ni','Ta'])
        writer.writerows(cand)
