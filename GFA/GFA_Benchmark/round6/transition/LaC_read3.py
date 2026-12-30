"""Independent reading of the original Fig. 1. No reader files needed."""
from pathlib import Path
from hashlib import sha256
import csv
import numpy as np
from PIL import Image
from scipy.ndimage import center_of_mass, label

here = Path(__file__).resolve().parent
source = here.parent / 'early' / 'LaCgr1.jpg'
print(sha256(source.read_bytes()).hexdigest())
r, g, b = np.array(Image.open(source)).astype(float).transpose(2,0,1)
matches = []
for size, mask in [(1,(b-r>40)&(b-g>40)),(2,(g-r>40)&(g-b>40)),(3,(r-b>40)&(r-g>40))]:
    l, n = label(mask)
    for i in range(1,n+1):
        y, x = center_of_mass(mask, l, i)
        if (l==i).sum()<5 or x>265:
            continue
        A = 50-(y-14.5)/(285.8-14.5)*35
        La = 50+0.5*(50-A)+(x-176)/(332.5-19.6)*35
        raw = np.array([La,A,100-La-A])
        rounded = np.rint(raw/2.5)*2.5
        assert rounded.sum() == 100 and np.max(abs(rounded-raw))<0.1
        matches.append([*rounded, size, *np.round([x,y,*raw],3)])
assert len({tuple(j[:3]) for j in matches}) == len(matches) == 24
assert sorted([j[0] for j in matches if j[3]==3 and j[2]==10]) == [57.5,60,62.5]
assert {j[1] for j in matches if j[2]==10}.issuperset({22.5,25,27.5,30,32.5})
assert all((p[0],p[1],p[2],p[3]) in [tuple(j[:4]) for j in matches]
           for p in [(60,30,10,3),(65,25,10,2)])
with open(here/'LaC_reader3.csv','w',newline='',encoding='utf-8-sig') as f:
    w = csv.writer(f)
    w.writerow(['La','Al','C','Dmm','x_px','y_px','La_raw','Al_raw','C_raw'])
    w.writerows(sorted(matches,key=lambda x:(-x[1],x[0])))
