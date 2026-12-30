"""Graphics-only check of how similar the traces appear on page 2 of 15/89.
Only reads the original PDFs. No instrument data and no inferences about provenance."""
from probe import fitz,file
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

# 89, Fig.1. Vector paths top = Sm55Al25Cu10Co10 3 mm, bottom = Sm55Al25Co20 4 mm.
with fitz.open(file(89))as d:
 items=max(d[1].get_drawings(),key=lambda s:len(s['items']))['items']
 assert len(items)==6724 and all(e[0]=='l'for e in items)
 breaks=np.flatnonzero(np.diff([z[1].x for z in items])<-100)+1
 assert len(breaks)==1
 # Each line contributes its first anchor. Final endpoints are not counted twice.
 bottom,top=np.split(np.array([[s[1].x,s[1].y] for s in items]),breaks)
assert len(bottom)==3367 and len(top)==3357 and top[:,1].mean()<bottom[:,1].mean()
print('89 anchors (lower, upper):',len(bottom),len(top))
a,b=np.polyfit(bottom[:20,1],top[:20,1],1)
print('89 affine calibration on first 20 only (top = a * bottom + b):',a,b)
print('89 first 100, Pearson r of 99 increments in drawing order:',np.corrcoef(np.diff(bottom[:100,1]),np.diff(top[:100,1]))[0,1])
A=bottom.copy()
A[:,1]=a*A[:,1]+b
def match(A,B,tol):
 # Symmetric coverage. No one-to-one mapping implied.
 dist=cKDTree(B/tol).query(A/tol,p=np.inf)[0]
 return int(np.sum(dist<=1)),len(A)
for dt,dy in ((.02,.08),(.04,.15),(.05,.20)):
 tol=np.array([dt*(272.023-53.516)/70,dy])
 print('89 angles +-deg, y +-pt',dt,dy, 'lower to upper',match(A,top,tol),'upper to lower',match(top,A,tol))
# 15, Fig.1. Raster height bands from the 1-bit embedded image with white mask.
with fitz.open(file(15)) as d:
 p=fitz.Pixmap(d,11)
 img=np.frombuffer(p.samples,np.uint8).reshape(p.height,p.width)
 assert img.shape==(1831,2199)
# Axis centers at 10° and 80°: pixel 145 and 2162 in 15, 53.516 and 272.023 pt in 89.
pxdeg=(2162-145)/70
theta=10+(np.arange(2199)-145)/pxdeg
def from_raster(lo,hi):
 mark=img[lo:hi]>0
 return mark.T@np.arange(lo,hi)/np.maximum(1,mark.sum(0))
def from_path(points):
 # Average at repeated x and linearly interpolate to raster pixel positions.
 x,id,c=np.unique(points[:,0],return_inverse=True,return_counts=True)
 y=np.bincount(id.ravel(),weights=points[:,1])/c
 return np.interp(theta,10+70*(x-53.516)/(272.023-53.516),y)
trace={'15-4':from_raster(865,1149),'15-3':from_raster(1185,1469),'89-4':from_path(bottom),'89-3Cu':from_path(top)}
sel=(theta>=12)&(theta<=68)
band={key:gaussian_filter1d(v,2)-gaussian_filter1d(v,12) for key,v in trace.items()}
print('Trace pair. r 12-68 deg, filtered fine detail, no alignment, then controls shifted by +/- 1 degree.')
for i,k in enumerate(band):
 for kk in list(band)[:i]:
  x,y=band[k],band[kk]
  print(k,kk,*(round(float(np.corrcoef(x[sel],np.roll(y,shift)[sel])[0,1]),5)for shift in (0,-round(pxdeg),round(pxdeg))))
