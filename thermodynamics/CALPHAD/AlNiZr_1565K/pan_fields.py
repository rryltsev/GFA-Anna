"""Только поля первичной кристаллизации. Температуры по проекции не присваиваются."""
from pathlib import Path
import csv,sys,hashlib,numpy as np
from PIL import Image
from scipy import ndimage as ndi
root=Path(__file__).resolve().parent
fn=Path(sys.argv[1])
hash0='c9f6aa6e721358f46f7529a85bedbf2407937a8f040ffa1b5ed73a00d2c2ab9c'
assert hashlib.sha256(fn.read_bytes()).hexdigest()==hash0
im=np.array(Image.open(fn).convert('RGB'),int)
r,g,b=im.transpose(2,0,1)
XX,YY=np.meshgrid(np.arange(im.shape[1]),np.arange(im.shape[0]))
al=(442-YY)/368
ni=(XX-41)/447.5-.5*al
inside=(al>0)&(ni>0)&(ni+al<1)
blue=(b-r>38)&(b-g>27)&(b>180)&inside
seeds={'Al3Zr':(252,146),'tau6':(298,182),'tau3':(284,258),'tau2':(316,365),'tau1':(248,346),'lambda2':(219,271),'tau7':(223,398),'NiZr2':(184,420),'Ni10Zr7':(315,432),'NiZr':(259,421),'Ni7Zr2':(377,412),'B2':(365,292)}
def mapper(t):
 lab,_=ndi.label(inside&(~ndi.binary_dilation(blue,iterations=t)))
 keys={lab[y,x]:name for name,(x,y)in seeds.items()}
 assert len(keys)==len(seeds)and 0 not in keys
 return lab,keys
labs=[mapper(i)for i in (3,4)]
dist=ndi.distance_transform_edt(~blue)
rows=[]
for row in csv.DictReader(open(root/'input/AN_137.csv',encoding='utf-8-sig')):
 if row['included']!='1'and row['marked_a']!='1':continue
 u,v=float(row['xAl']),float(row['xNi'])
 x,y=round(41+447.5*(v+.5*u)),round(442-368*u)
 names=set(keys.get(lab[y,x],'?')for lab,keys in labs)
 # Вывод только для внутренних пикселей на обеих эрозиях.
 field=next(iter(names)) if len(names)==1 and dist[y,x]>=4 else '?'
 rows.append(dict(code=row['code'],marked_a=row['marked_a'],x_px=x,y_px=y,d_blue_px=round(dist[y,x],2),primary_field=field))
with (root/'input/pan_fields.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
from collections import Counter
print(Counter((r['marked_a'],r['primary_field'])for r in rows))
