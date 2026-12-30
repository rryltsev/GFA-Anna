"""Approximate reading of Fig. 1, identifying a range around the nominal formula only."""
import csv
from pathlib import Path
import numpy as np
from PIL import Image
R=Path(__file__).resolve().parent
assert Image.open(R/'fig_gr1_lrg.jpg').size==(1296,1030)
# Pixel centres on the publisher's image, from upper left. Ho corner at 
# the intersection of the centre lines (not the tip of the thick line).
cal=[(0,0,1125,876.5),(0,1/4,453.5,876.5),(0,7/19,130.5,876.5),(1/3,0,679.5,103.5)]
A=np.array([[1,a,c] for a,c,x,y in cal])
XY=np.array([[x,y] for a,c,x,y in cal])
K=np.linalg.lstsq(A,XY,rcond=None)[0]
print('calibration, x,y as function of 1,Al,Co',K)
print('largest calibration error, pixels',abs(A@K-XY).max())
def frac(x,y):
    al,co=np.linalg.solve(K[1:].T,np.array([x,y])-K[0])
    return al,co,1-al-co
rows=[]
for name,x,y in [('1',629,388),('2',481,504),('3_Al_rich',400,597),('3_Co_rich',320,736)]:
    al,co,ho=frac(x,y)
    # Orthogonal projection to constant 6/9 Ho in concentration coordinates.
    delta=(9*(co-al)-1)/2
    row=[name,x,y,100*al,100*co,100*ho,9*co-2,1-9*al,delta] if name.startswith('3') else [name,x,y,100*al,100*co,100*ho,'','','']
    rows.append(row)
    print(row)
print('nominal Ho6Co2Al pixel:',np.array([1,1/9,2/9])@K)
with (R/'figure1.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.writer(f)
    w.writerow('label pixel_x pixel_y Al_pct Co_pct Ho_pct x_Co x_Al x_projected'.split())
    w.writerows(rows)
