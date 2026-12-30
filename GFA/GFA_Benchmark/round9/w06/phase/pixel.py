"""Independent numerical audit of figure 11a. The printed labels are primary."""
import csv
from pathlib import Path
from PIL import Image
import numpy as np
from scipy.ndimage import label,find_objects
d=Path(__file__).resolve().parent
a=np.asarray(Image.open(d/'hep11_lrg.jpg').convert('RGB'))
idx,n=label((a[:,:,0]>180)&(a[:,:,1]<50)&(a[:,:,2]<50))
markers=[[(s[1].start+s[1].stop-1)/2,(s[0].start+s[0].stop-1)/2] for s in find_objects(idx) if s[1].stop-s[1].start>a.shape[1]*.009 and s[1].start<a.shape[1]*.5]
assert a.shape[:2]==(1238,2962) and len(markers)==9
markers=markers[1:] # first component is legend
# Assignments read visually, row order follows scan in y then x.
formulas=dict(Zn=(0,0,1),MgYbZn5=(1,1,5),YbZn2=(0,1,2),MgZn2=(1,0,2),MgYbZn4=(1,1,4),YbMg2=(2,1,0),Mg=(1,0,0),Yb=(0,1,0))
verts=np.array([markers[-2],markers[-1],markers[0]])
with (d/'fig11a_check.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f)
 w.writerow('label x_px y_px formula_Mg formula_Yb formula_Zn apparent_Mg apparent_Yb apparent_Zn pixel_offset'.split())
 for (form,stoich),point in zip(formulas.items(),markers):
  p=np.array(stoich)/sum(stoich)
  pp=np.linalg.solve(np.vstack([verts.T,np.ones(3)]),[*point,1])
  w.writerow([form,*point,*np.round(100*p,4),*np.round(100*pp,4),round(np.linalg.norm(point-p@verts),3)])

# Confirm the mid-edge marker has an isolated white centre.
mid=verts[1:].mean(axis=0)
x0,y0=np.floor(mid-[52,57]).astype(int)
roi=a[y0:y0+116,x0:x0+120,:]
ix,ns=label(roi.min(axis=2)>234)
centres=[]
for i,(ys,xs) in enumerate(find_objects(ix),1):
    if xs.start==0 or ys.start==0 or xs.stop==roi.shape[1] or ys.stop==roi.shape[0]: continue
    nwhite=int(np.sum(ix==i))
    if nwhite<30:continue
    centres.append((x0+(xs.start+xs.stop-1)/2, y0+(ys.start+ys.stop-1)/2,nwhite))
assert len(centres)==1 and np.linalg.norm(mid-centres[0][:2])<15
print('YbZn edge midpoint, isolated white centre x y pixels',mid,centres)
