"""Audit of the example in the notes. This is an estimate from a calculated diagram."""
from pathlib import Path
from PIL import Image
import numpy as np
a=np.asarray(Image.open(Path(__file__).with_name('caMg23h8.jpg')).convert('L'))
assert a.shape==(1584,1697)
def groups(mask):
    ind=np.where(mask)[0]
    return [r for r in np.split(ind,np.where(np.diff(ind)>1)[0]+1) if len(r)]
def axes(axis):return [r.mean() for r in groups((a<100).sum(axis=axis)>1000)]
x0,x1=axes(0)
y0,y1=axes(1)
print('Ca–Mg Fig. 8 axis bounds',x0,x1,y0,y1)
i=round(y1-(400-200)/700*(y1-y0))
g=groups(a[i,1175:1210]<135)
assert len(g)==2
for t in g:
 x=t.mean()+1175
 print('y',i,'x',x,'Mg at. percent',round(100*(x-x0)/(x1-x0),2),'width px',t.size)
