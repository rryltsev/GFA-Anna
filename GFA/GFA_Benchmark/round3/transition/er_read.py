"""Digitize Fig. 1a of Lu et al. 2024 from the publisher JPG.

The five red stars have independent tabular compositions. The black circles
are located from their optical centroids, without a chemical grid assumption.
"""
import csv
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import label, find_objects

# Axis ticks and vertices. Pixel coordinates refer to the 1269 x 465 original.
ij=np.array([[151.5,397],[221.5,397],[291.5,397],[361.5,397],[431.5,397],[501,397],
[116.5,336.5],[536.5,336.5],[151.5,275.5],[501.5,275.5],[186.5,214.5],[466.5,214.5],
[221.5,153.5],[431.5,153.5],[256.5,92.5],[396.5,92.5],[291.5,32],[361.5,32]])
at=np.array([[66,12,22],[68,10,22],[70,8,22],[72,6,22],[74,4,22],[76,2,22],
[64,12,24],[76,0,24],[64,10,26],[74,0,26],[64,8,28],[72,0,28],
[64,6,30],[70,0,30],[64,4,32],[68,0,32],[64,2,34],[66,0,34]])
A=np.linalg.lstsq(np.c_[ij,np.ones(len(ij))],at,rcond=None)[0]
img=np.asarray(Image.open('ErFigChina.jpg'))
regions,n=label(img[:,:550,:3].max(-1)<80)
centres=[]
for k,(ys,xs) in enumerate(find_objects(regions),1):
    if not(7<=ys.stop-ys.start<=12 and 7<=xs.stop-xs.start<=12):
        continue
    y,x=np.nonzero(regions==k)
    if not(245<x.mean()<510 and 62<y.mean()<385 and len(y)>48):
        continue
    centres.append((x.mean(),y.mean(),None))
centres +=[(336.5,230,[68.5,4,27.5]),(355,230,[69,3.5,27.5]),(361.5,275.5,[70,4,26]),
           (380,303.5,[71,4,25]),(397,303.5,[71.5,3.5,25])]
assert len(centres)==21, (len(centres),centres)
raw=[]
for i,(x,y,t) in enumerate(sorted(centres,key=lambda v:(round(v[1]/8),v[0])),1):
    q=np.array([x,y,1])@A
    raw.append(dict(id=i,px=x,py=y,Co=q[0],Er=q[1],B=q[2],Dmm='1' if t else '<1',
                    known='/'.join(map(str,t)) if t else ''))
    print(i,f'{x:.2f} {y:.2f}',q.round(3),t or "",'grid error',round(max(abs(q-np.round(2*q)/2)),3))
with open('er_raw.csv','w',encoding='utf8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(raw[0]));w.writeheader();w.writerows(raw)
