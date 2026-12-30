"""Compare published nominal-composition traces. These checks do not infer a rod limit."""
from pathlib import Path as P
import csv,itertools,math
import numpy as np
from PIL import Image
import pymupdf as fitz
with fitz.open('../../../round3/light/Sr.pdf') as d:
    n=d[1].get_images()[0][0]
    pix=fitz.Pixmap(d,n);pix.save('sr12_native.png')
with fitz.open('CN102002648B.pdf') as d:
    d[6].get_pixmap(matrix=fitz.Matrix(4,4),clip=fitz.Rect(174,109,446,163)).save('srCN_trace.png')
def trace(name,left,right,y0,y1,limit,mode):
    a=np.asarray(Image.open(name).convert('RGB')).astype(float)
    if mode=='red':
        w=np.clip((a[:,:,0]-a[:,:,1])-16,0,255)
    elif mode=='blue':
        w=np.clip((a[:,:,2]-a[:,:,0])-12,0,255)
    else:
        w=np.clip(192-a[:,:,0],0,255)
    px=[]
    for x in range(math.ceil(left)+2,math.floor(right)-1):
        y=np.arange(y0,y1)
        if limit and x>=limit[0]:y=y[y>=limit[1]]
        v=w[y,x]
        if v.sum()<=0:continue
        px.append((10+70*(x-left)/(right-left),-np.average(y,weights=v)))
    return np.array(px)
data={
    'Scripta2009_F1b':trace('Sr09_1.jpg',18,248,147,198,(182,171),'blue'),
    'CN102002648B_F1':trace('srCN_trace.png',64.5,995.5,0,176,(610,85),'gray'),
    'JMR2012_F1a':trace('sr12_native.png',24,239.5,15,150,None,'red')
}
grid=np.arange(12,78.01,1/3)
keys=list(data)
def resample(px,degree):
    return np.interp(degree,px[:,0],px[:,1])
def residual(x):
    k=np.arange(-7,8)
    w=np.exp(-.5*(k/2.75)**2)
    return (x-np.convolve(x,w/w.sum(),'same'))[7:-7]
def cor(x,y):
    return np.corrcoef(x,y)[0,1]
def dump(path,cols,rows):
    with P(path).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(cols);w.writerows(rows)
ys=[resample(data[k],grid) for k in keys]
dump('sr_trace.csv',['two_theta_deg']+keys,zip(grid,*ys))
rows=[]
for (k,q),(j,r) in itertools.combinations(data.items(),2):
    a,b=resample(q,grid),resample(r,grid)
    peak_a=grid[np.where(grid>23,np.where(grid<35,a,-np.inf),-np.inf).argmax()]
    peak_b=grid[np.where(grid>23,np.where(grid<35,b,-np.inf),-np.inf).argmax()]
    ok=(grid>53)&(grid<75)
    diff=cor(np.diff(a[ok]),np.diff(b[ok]))
    rows.append([k,j,len(q),len(r),peak_a,peak_b,cor(a,b),cor(residual(a),residual(b)),diff])
dump('sr_similarity.csv','source_a,source_b,px_a,px_b,peak_a_deg,peak_b_deg,profile_r,highpass_r,difference53_75_r'.split(','),rows)
print(rows)
