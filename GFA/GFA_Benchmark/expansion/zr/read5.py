"""Duan 2008 Fig. 5.1. Digitization in raster coordinates of Duan75.png."""
import numpy as np,csv
from PIL import Image
from scipy.ndimage import label,find_objects,distance_transform_edt,maximum_filter
p=np.asarray(Image.open('Duan75.png'))[:,:,:3]
a=p[465:650,455:640,:]
masks={'<=6':(0,0,0),'>=6':(0,0,255),'>=8':(255,0,0),'>=4':(0,255,255),'<=4':(0,255,0)}
rows=[]
for d,rgb in masks.items():
 mask=np.max(np.abs(a-np.asarray(rgb)),axis=2)<80
 depth=distance_transform_edt(mask)
 labels,l=label((depth==maximum_filter(depth,13))&(depth>5))
 for idx,sl in enumerate(find_objects(labels),1):
    y,x=np.where(labels[sl]==idx)
    xm=x.mean()+sl[1].start+455
    ym=y.mean()+sl[0].start+465
    cu=(678.7-ym)*60/(678.7-285.8)
    zr=40+(xm-298)*60/(858-298)-cu/2
    be=100-cu-zr
    pts=np.array([cu,zr,be])
    rounded=2.5*np.round(pts/2.5)
    if np.max(np.abs(pts-rounded))>.55:
        rounded=np.round(pts)
    rows.append((xm,ym,cu,zr,be,*rounded,d))
with open('reader1.csv','w',encoding='utf8',newline='') as f:
 w=csv.writer(f)
 w.writerow(['x','y','Cu_raw','Zr_raw','Be_raw','Cu','Zr','Be','Dmm'])
 for row in sorted(rows,key=lambda z:(-z[5],z[6])):
    print([round(float(v),2) for v in row[:-1]],row[-1])
    w.writerow(row)
