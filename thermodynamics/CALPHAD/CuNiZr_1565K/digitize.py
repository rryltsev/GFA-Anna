"""Optional. Read Figure 6 from the same user-supplied copy of Hermana et al., Article in Press, page 6."""
import hashlib,sys,csv
from pathlib import Path
from PIL import Image
import numpy as np
from scipy import ndimage as ndi
root=Path(__file__).parent.resolve()
if __name__=='__main__':
 import fitz
 fn=Path(sys.argv[1])
 assert hashlib.sha256(fn.read_bytes()).hexdigest()=='910c40b58d6b91b2e0a7939f9e55976036f632b26221653c30b0c5247ca139c4'
 doc=fitz.open(fn);p=fitz.Pixmap(doc,105)
 im=np.array(Image.frombytes('RGB',(p.width,p.height),p.samples).convert('L'))
 assert im.shape==(1299,1364)
 masks=[]
 for wide in [0,1,2]:
  ink=im<125
  if wide:ink=ndi.binary_dilation(ink,iterations=wide)
  lab,_=ndi.label(~ink)
  assert lab[1015,470]!=0 and lab[1111,1176]!=0
  field=ndi.binary_fill_holes((lab==lab[1015,470])|(lab==lab[1111,1176]))
  assert 44500<field.sum()<60000
  masks.append(field)
 ref=masks[1];ds=ndi.distance_transform_edt(ref)-ndi.distance_transform_edt(~ref)
 pts=[]
 for n in range(1,99):
  for c in range(1,100-n):
   # Image vertices (101,1116), (1265,1116), (683,108) for Zr,Cu,Ni.
   u,v=round(101+1164*(c+n/2)/100),round(1116-1008*n/100)
   pts.append(dict(Cu_atpct=c,Ni_atpct=n,Zr_atpct=100-c-n,u_px=u,v_px=v,liquid_region=int(ref[v,u]),signed_distance_px=round(ds[v,u],3),clear=int(abs(ds[v,u])>=8 and len(set(a[v,u]for a in masks))==1)))
 with (root/'input/fig6_mask.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(pts[0]));w.writeheader();w.writerows(pts)
 print('Fig. 6',len(pts),sum(p['clear']for p in pts),sum(p['liquid_region']for p in pts))
