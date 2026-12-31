"""Read chapter 1 chart pixels. No embedded object is launched. See README for scope."""
import argparse, hashlib, io, json, re, struct, zipfile
from pathlib import Path
import numpy as np
from PIL import Image
import csv

BASE=Path(__file__).resolve().parent
chapter_hash='7c5a5e4e4f6d45819ee2b2a04c8f19b37f6c335a8e61effebd26c475a47741f5'
# Embedded PNG, system, Fig. 1.3, nominal left/top border, abs(bottom axis H),
# number of Y intervals. Table 1.3.21 in kJ/mol of atoms, magnitude.
MAIN=[(69,'Cu-In','5b',56,17,.45,9,.405),
      (122,'Cu-Zr','21a*',71,12,25,5,15.13),
      (123,'Ni-Zr','21b*',66,16,50,5,48.8),
      (145,'Al-Sc','35b',70,7,50,10,43.0),
      (151,'Al-Ti','39b',58,11,45,9,41.5)]
# Additional checks near x=.5 only, with visible coordinate ticks and color.
EXTRA=[
 (75,'Cu-Ga','11',168,809,83,600,14,'violet',350,8.30),
 (79,'Bi-In','15',158,759,132,563,2,'olive',370,1.27),
 (127,'Co-Zr','22b',179,610,105,485,50,'violet',373,None),
 (131,'Al-Ho','25b',116,558,85,413,60,'green',319,45.0),
 (134,'Al-Sm','28',186,897,164,593,60,'blue',445,47.0),
 (140,'Al-Nd','32a',128,617,79,458,60,'red',252,47.2),
 (141,'Al-Gd','32b',134,644,100,443,50,'olive',275,47.0)]

def save(name,rows):
    with (BASE/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})

def calibrate(grey,border,n,span):
    coords=[]
    for k in range(1,n):
        j=round(border+k*span/n)
        p=np.arange(j-3,j+4)
        w=(255-grey[p])
        assert w.sum()>20
        coords.append(p@w/w.sum())
    t=np.arange(1,n)/n
    slope,offset=np.polyfit(t,coords,1)
    return offset,slope,np.max(abs(slope*t+offset-coords))

def blue(a,cfg,exponent=2):
    i,sys,fig,x0,y0,h,n,tab=cfg
    g=a.mean(axis=2)
    X0,L,rx=calibrate(np.median(g[60:520,:],axis=0),x0,10,776)
    Y0,D,ry=calibrate(np.median(g[:,95:810],axis=1),y0,n,545)
    r,green,b=a.transpose(2,0,1)
    x=np.arange(round(X0)+11,round(X0+L)-10)
    w=np.maximum(np.minimum(b-r,b-green)[:,x],0)**exponent
    w[round(Y0+D):]=0
    assert np.min(w.sum(axis=0))>5
    y=w.T@np.arange(len(r))/w.sum(axis=0)
    return (x-X0)/L,(Y0-y)*h/D,dict(n=i,x0=X0,dx=L,y0=Y0,dy=D,
            max_grid_x_px=rx,max_grid_y_px=ry,x_per_pixel=1/L,H_per_pixel=h/D)

def extra(a,cfg,threshold=1):
    i,sys,fig,x0,x1,y0,y1,h,c,top,tab=cfg
    r,g,b=a.transpose(2,0,1)
    w={'violet':np.minimum(r,b)-g,'green':g-np.maximum(r,b),'red':r-np.maximum(g,b),
       'blue':b-np.maximum(g,r),'olive':np.minimum(r,g)-b}[c]
    w=(w>threshold*(35 if c=='olive' else 45 if i==127 else 80))*w
    w[:top,:]=0
    x=np.arange(round(x0+.345*(x1-x0)),round(x0+.655*(x1-x0)))
    x=x[w[:,x].sum(axis=0)>0]
    y=w[:,x].T@np.arange(len(r))/w[:,x].sum(axis=0)
    u,v=(x-x0)/(x1-x0),(y0-y)*h/(y1-y0)
    assert min(u)<.5<max(u)
    return u,v

def ole_check(z,i,a):
    # Check if both embedded DIB pixel buffers equal the PNG.
    b=z.read('word/embeddings/oleObject'+str(i-19)+'.bin')
    assert b'PBrush' in b
    found=[]
    for q in re.finditer(rb'\x28\x00\x00\x00',b):
        j=q.start()
        if j+20>len(b):continue
        sz,w,h,planes,bits,comp=struct.unpack_from('<IIIHHI',b,j)
        if (w,h,planes,bits,comp)!=(a.shape[1],a.shape[0],1,24,0):continue
        stride=((3*w+3)//4)*4
        data=b[j+40:j+40+stride*h]
        rgb=np.frombuffer(data,dtype=np.uint8).reshape(h,stride)[::-1,:3*w].reshape(h,w,3)[:,:,::-1]
        assert np.array_equal(rgb,a)
        found.append(j)
    assert len(found)==2
    return dict(ole=i-19,sha256=hashlib.sha256(b).hexdigest(),DIB_offsets=found,verified_RGB=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('chapter',type=Path)
    p=ap.parse_args()
    b=p.chapter.read_bytes()
    assert hashlib.sha256(b).hexdigest()==chapter_hash
    z=zipfile.ZipFile(io.BytesIO(b))
    meta=dict(document_sha256=chapter_hash,media={},PBrush=[])
    points=[]; gr=[]; summary=[]
    for cfg in MAIN+EXTRA:
        i,sys,fig=cfg[:3];tab=cfg[-1]
        path='word/media/image'+str(i)+('.png' if cfg in MAIN else '.jpeg')
        data=z.read(path)
        a=np.asarray(Image.open(io.BytesIO(data)).convert('RGB'),float)
        meta['media'][path]=dict(sha256=hashlib.sha256(data).hexdigest(),width=a.shape[1],height=a.shape[0])
        if i in (122,123):meta['PBrush'].append(ole_check(z,i,a))
        if cfg in MAIN:
            x,y,cal=blue(a,cfg)
            gr.append(cal)
            reverse=blue(a,cfg,exponent=1)[1]
            q=abs(np.interp(.5,x,y-reverse))
            for u,v,v2 in zip(x,y,reverse):
                points.append(dict(system=sys,figure='1.3.'+fig,xB=u,H_graph=v,H_linear_weight=v2))
        else:
            x,y=extra(a,cfg)
            q=max(abs(np.interp(.5,*extra(a,cfg,t))-np.interp(.5,x,y)) for t in (.85,1.15))
        h=np.interp(.5,x,y)
        summary.append(dict(system=sys,figure='1.3.'+fig,method='blue' if cfg in MAIN else 'central_visual_check',
              H_graph_50=h,H_table_1321=None if tab is None else -tab,
              table_minus_graph=None if tab is None else -tab-h,
              H_lowest_visible=min(y),xB_at_lowest_visible=x[np.argmin(y)],
              nearest_left=max(x[x<=.5]),nearest_right=min(x[x>=.5]),sensitivity_50=q))
    save('curves.csv',points)
    save('chart_centers.csv',summary)
    save('grid.csv',gr)
    # MIAS Fig 1.3.21a, central solid line. A fixed strip separates the solid line
    # from experimental symbols and the dashed lower branch around x_Zr=.5.
    fn='word/media/image120.png'
    data=z.read(fn)
    a=np.asarray(Image.open(io.BytesIO(data)).convert('RGB'),float)
    meta['media'][fn]=dict(sha256=hashlib.sha256(data).hexdigest(),width=a.shape[1],height=a.shape[0])
    x=np.arange(370,378)
    y=np.arange(329,337)
    w=255-a[329:337,370:378,:].mean(axis=2)
    H=(19-y@w/w.sum(axis=0))*25/(539.5-19)
    meta['CuZr_MIAS_1540K']=dict(figure='1.3.21a',H50=float(np.interp((86.5+660)/2,x,H)),H_strip=H.tolist())
    (BASE/'media.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf8')
    print('Checked',len(summary),'chart centers and',len(points),'pixels from five blue curves.')
    print(meta['CuZr_MIAS_1540K'])
if __name__=='__main__':main()
