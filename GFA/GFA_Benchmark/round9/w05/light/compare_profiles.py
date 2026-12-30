"""Comparison of public plotted XRD traces. Not raw diffraction intensities or a size estimate."""
import csv, pathlib, hashlib, sys,itertools
D=pathlib.Path(__file__).resolve().parent
B=D.parents[2]
sys.path.insert(0,str(B/'local_lib'))
from PIL import Image
import numpy as np
from scipy.ndimage import gaussian_filter1d
import pymupdf as pm
apl=pm.open(B/'round3/light/Tm2.pdf')
assert apl[1].get_images()[0][0]==26
figure=apl.extract_image(26)
assert figure['ext']=='jpeg'
(D/'TmFig1.jpg').write_bytes(figure['image'])
def trace(path,rgb,lo,hi,peaklo,a,b,threshold):
 # X calibration uses the pixel positions of 10° and 80° ticks.
 # Use a narrower vertical window outside the main peak to avoid the labels.
 ar=np.array(Image.open(D/path).convert('RGB'),float)
 xx=np.arange(ar.shape[1])
 x=10+70*(xx-a)/(b-a)
 y=np.arange(ar.shape[0])[:,None]
 red,green,blue=ar.transpose(2,0,1)
 ink={'R':red-np.maximum(green,blue),'K':255-np.maximum.reduce([red,blue,green]),'G':green-np.maximum(red,blue),'B':blue-np.maximum(green,red)}[rgb]
 lim=np.where((x>28)&(x<42),peaklo,lo)
 weight=np.maximum(ink-threshold,0)*((y>=lim)&(y<hi))
 obs=(weight.sum(axis=0)>0)&(x>10.5)&(x<79.5)
 ym=-(weight*y).sum(axis=0)[obs]/weight.sum(axis=0)[obs]
 return x[obs],ym
def extract(threshold):
 raw={}
 raw['APL-Tm55']=trace('TmFig1.jpg','R',329,388,295,59.1,680.2,threshold)
 raw['APL-Tm39']=trace('TmFig1.jpg','K',418,458,399,59.1,680.2,threshold)
 raw['JN-Tm55']=trace('Lugr1.jpg','K',165,186,128,24.8,335.5,threshold)
 raw['JN-Tm39']=trace('Lugr1.jpg','R',200,229,170,24.8,335.5,threshold)
 raw['JN-Lu39']=trace('Lugr1.jpg','G',118,147,94,24.8,335.5,threshold)
 raw['JN-Lu55']=trace('Lugr1.jpg','B',71,103,30,24.8,335.5,threshold)
 return raw
def highpass(x,f,s):
 vals=np.interp(x,*raw[f])
 return vals-gaussian_filter1d(vals,s, mode='nearest')
x=np.arange(12.,78.,.1)

windows=[(12,78),(12,24),(24,31),(31,39),(39,50),(50,65),(65,78)]
rows=[];coords=[]
for threshold in (28,38,48):
 raw=extract(threshold)
 for key,(xp,yp) in raw.items():
  if threshold==38:
   coords.extend(dict(line=key,angle_deg=a,minus_pixel_y=y) for a,y in zip(xp,yp))
 for sigma in (0.4,0.5,0.9):
  for a,b in itertools.combinations(raw,2):
   y1=highpass(x,a,sigma*10)
   y2=highpass(x,b,sigma*10)
   for lo,hi in windows:
    mask=(lo<=x)&(x<hi)
    r=float(np.corrcoef(y1[mask],y2[mask])[0,1])
    rows.append(dict(threshold=threshold,sigma_deg=sigma,line1=a,line2=b,start=lo,stop=hi,r=round(r,5)))
for f,rs in (('profiles.csv',coords),('profile_check.csv',rows)):
 with (D/f).open('w',encoding='utf-8-sig',newline='')as fp:
  w=csv.DictWriter(fp,list(rs[0]),lineterminator='\n')
  w.writeheader();w.writerows(rs)
for a,b in itertools.combinations(raw,2):
 sub=[q for q in rows if q['line1']==a and q['line2']==b and q['start']==12 and q['stop']==78]
 primary=next(q for q in sub if q['threshold']==38 and q['sigma_deg']==0.5)
 print(a,b,primary['r'],min(q['r']for q in sub),max(q['r']for q in sub))

