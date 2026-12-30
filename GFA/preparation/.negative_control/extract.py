"""Estimate visible Ag-Co-Cr marker centres, NOT the original experimental table.
Source: Xie et al., Materialia 39 (2025) 102375, doi:10.1016/j.mtla.2025.102375, Fig. 1a.
PDF: https://www.iop.cas.cn/xwzx/kydt/202511/P020251107348989159778.pdf
SHA256 53bda83f0df9b1ce475c9f58daccac49a69427f5a6023051b245d8e57299c550
panel.png is the direct crop (0,0,752,573) of the PDF page 2 embedded 1505x1146 raster:
    pypdf.PdfReader("xie.pdf").pages[1].images[0].image.crop((0,0,752,573)).save("panel.png")
Requires numpy scipy Pillow. Coordinates are pixel centres, integer indices start at zero.
Only for coarse coverage tests. Overlapping and completely occluded markers are not resolvable.
Use all ink pixels to bound distance to nearest measured composition. Never use number of
identified centres as sample count, or these coordinates for evaluating hit rates or training.
"""
import numpy as np
from PIL import Image,ImageDraw
from scipy import ndimage as nd
from scipy.spatial.distance import cdist
from pathlib import Path
import csv, json
D=Path(__file__).resolve().parent
im=Image.open(D/'panel.png').convert('RGB')
a=np.array(im,dtype=np.int32)
r,g,b=a.transpose(2,0,1)
yy,xx=np.indices((im.height,im.width))
valid=(yy>90)&(yy<505)&(xx>95)&(xx<555)
ink=np.clip((b-r)/231.,0,1)*valid
mask=(b-r>=120)&(g-r>80)&valid

# Recover left/right edges by dark-pixel weighted centroids. Grid/tick intersections rejected.
def axes():
    lines=[]
    for sign in [-1,1]:
        y=np.arange(51,511)
        ix=np.round(332+sign*(y-46)*.57735).astype(int)[:,None]+np.arange(-5,6)
        wt=255.-b[y[:,None],ix]
        x=(wt*ix).sum(1)/wt.sum(1)
        for _ in range(3):
            m,c=np.polyfit(y,x,1)
            keep=np.abs(x-y*m-c)<0.25
            x,y=x[keep],y[keep]
        lines.append((m,c))
    w=255.-b[514:522,61:603]
    base=float(np.median((np.arange(514,522)[:,None]*w).sum(0)/w.sum(0)))
    (l,h),(r,k)=lines
    top=(k-h)/(l-r)
    return np.array([[base,r*base+k],[top,l*top+h],[base,l*base+h]])
corners=axes() # rows Ag, Co, Cr, columns y, x
inverse=np.linalg.inv(np.c_[corners,np.ones(3)])
def compose(yx):
    return 100*np.c_[yx,np.ones(len(yx))]@inverse

# Circular edge detector, tuned to the isolated symbols only. Thresholded radius
# 3.89 px verified below. Search 1/4 px centre grid. Ignore flat overlapping cores.
ang=np.arange(48)*np.pi/24
directions=np.column_stack((np.sin(ang),np.cos(ang)))
def alpha(centres,radius):
    return nd.map_coordinates(ink,(centres[:,None,:]+radius*directions).transpose(2,0,1),order=1)
def candidates():
    coarse=np.argwhere(nd.distance_transform_edt(mask)>=2.6)
    yy,xx=np.indices((4,4))
    shifts=(np.column_stack((yy.ravel(),xx.ravel()))-2)/4.
    p=(coarse[:,None,:]+shifts).reshape(-1,2)
    scores=[]
    for chunk in np.array_split(p,40):
        outer=alpha(chunk,4.8)
        edge=alpha(chunk,3.89)
        inner=alpha(chunk,3.0)
        strength=np.exp(-((edge-.5)/.16)**2)*np.clip((inner-outer)/.85,0,1)
        sc=strength.mean(axis=1)
        sc[inner.min(axis=1)<.61]=0
        scores.append(sc)
    scores=np.concatenate(scores)
    keep=scores>=0.14
    return p[keep],scores[keep]

def select(p,scores):
    excluded=np.zeros((im.height*4,im.width*4),bool)
    found=[]
    y,x=np.indices((25,25))-12
    disk=(y*y+x*x)<=12**2
    for i in np.argsort(-scores,kind='stable'):
        y,x=np.round(p[i]*4).astype(int)
        if excluded[y,x]:continue
        excluded[y-12:y+13,x-12:x+13]|=disk
        found.append(i)
    return p[found],scores[found]
p,score=select(*candidates())

# Compare independently to connected-component centroids for clean markers.
lab,n=nd.label(mask,np.ones((3,3)))
sizes=np.bincount(lab.ravel())[1:]
ids=np.nonzero((sizes>=43)&(sizes<=53))[0]+1
isolated=np.array(nd.center_of_mass(mask,lab,ids))
closest=cdist(isolated,p)
reg=np.min(closest,axis=1)
com=compose(p)
ip=np.argwhere(mask)
ink_com=compose(ip)
scale=np.linalg.norm(100*inverse[:2],axis=0).max()
stats=dict(corners_yx_Ag_Co_Cr=corners.tolist(),max_at_percent_per_px=float(scale),
           median_edge_alpha_r3_89=float(np.median(alpha(isolated,3.89))),
           clean_symbols=len(isolated),max_centroid_deviation_px=float(reg.max()),
           rms_centroid_deviation_px=float(np.mean(reg**2)**.5),
           visible_centres=len(p),ink_pixels=len(ip),
           range_centres_Ag_Co_Cr=[com.min(0).tolist(),com.max(0).tolist()],
           range_ink_Ag_Co_Cr=[ink_com.min(0).tolist(),ink_com.max(0).tolist()])
print(stats)
(D/'calibration.json').write_text(json.dumps(stats,indent=2),encoding='utf-8')
with (D/'AgCoCr_estimates.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['Ag','Co','Cr','x_px','y_px','circle_score','isolated'])
    for (y,x),cc,ss,mind in zip(p,com,score,closest.min(axis=0)):
        w.writerow([*['%.5f'%q for q in cc],x,y,round(ss,4),int(mind<.6)])
# All blue marker pixels. Nearest-neighbour distances in this set approximate the lower
# edge of the nearest-marker distance. Pixel set includes the interior of overlapping dots.
np.savetxt(D/'AgCoCr_ink.csv',np.column_stack((ink_com,ip[:,::-1])),delimiter=',',
           fmt=['%.5f','%.5f','%.5f','%d','%d'],header='Ag,Co,Cr,x_px,y_px',comments='')
overlay=im.resize((im.width*2,im.height*2))
draw=ImageDraw.Draw(overlay)
for i in range(3):
    y,x=(corners[i]+.5)*2
    v,u=(corners[(i+1)%3]+.5)*2
    draw.line((x,y,u,v),fill='orange',width=1)
for (y,x),s in zip(p,score):
    y,x=(np.array([y,x])+.5)*2
    draw.ellipse((x-1.8,y-1.8,x+1.8,y+1.8),fill='red' if s>=.27 else 'yellow')
overlay.save(D/'overlay.png')

