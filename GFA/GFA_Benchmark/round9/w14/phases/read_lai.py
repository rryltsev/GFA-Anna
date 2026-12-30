"""Fresh transcription from the publisher figure and local author's paper.
No input from benchmark outcomes, earlier transcriptions or other scripts.
"""
from pathlib import Path
import csv, hashlib, json
from PIL import Image
import pymupdf as fitz
import numpy as np
D=Path(__file__).resolve().parent
PAPER=Path.home()/'Downloads'/'lai2020.pdf'
IMG=D/'../../../expansion/iron/CoWBgr1_lrg.jpg'
SRC='https://ars.els-cdn.com/content/image/1-s2.0-S0022309320303070-gr1_lrg.jpg'
LINK='https://doi.org/10.1016/j.jnoncrysol.2020.120194'
def hash_file(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,names,rows):
    with (D/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(names.split())
        for v in rows:
            assert len(v)==len(names.split())
            w.writerow(v)
def sources():
    assert hash_file(PAPER)=='0f003dfe3f2ce45e96c8aa01a5722f7a7b80720d6339ac713480486578d49e47'
    assert hash_file(IMG)=='2145be49e538614f3528658ca6368c38a975b28be17e198379dcd54c48d08b42'
    with fitz.open(PAPER) as doc:
        assert len(doc)==6 and LINK in doc[0].get_text()
        for i,page in enumerate(doc):
            page.get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(D/('lai_pg%d.png'%(i+1)))
        for name,i,rect in [('lai_tab1',4,(35,55,290,167)),('lai_tab2',6,(34,55,558,150)),('lai_text',4,(304,445,562,747)),('lai_fig4',5,(40,48,289,265))]:
            doc[i-1].get_pixmap(matrix=fitz.Matrix(4,4),clip=fitz.Rect(rect)).save(D/(name+'.png'))
    im=Image.open(IMG)
    im.crop((0,0,1520,1390)).save(D/'lai_map.png')
    im.crop((730,1850,1605,2590)).save(D/'lai_xrd_labels.png')
    save('lai_sources.csv','asset source sha256', [['$HOME/Downloads/lai2020.pdf',LINK,hash_file(PAPER)],['expansion/iron/CoWBgr1_lrg.jpg',SRC,hash_file(IMG)]])
# Pixel x,y in independent visual reading, top to bottom, left to right.
symbols=[
(595,525,'G'),(747,563,'G'),(639,601,'R'),(530,638,'G'),(834,638,'K'),
(725,675,'R'),(617,713,'G'),(921,713,'K'),(812,751,'S'),(703,789,'G'),
(1008,789,'K'),(594,826,'K'),(899,826,'R'),(790,864,'R'),(681,901,'G'),
(986,901,'G'),(878,939,'S'),(769,977,'G'),(1072,977,'K'),(660,1014,'K'),
(964,1014,'G'),(855,1052,'S'),(747,1090,'G'),(942,1127,'K'),(834,1164,'K')]
key={'G':'1.0','R':'2.0','S':'1.5','K':'<1.0'}
name={'R':'красная звезда','G':'зелёный круг','S':'синий круг','K':'чёрно-белый круг'}
tab1=[('Co69W17B14','1.0'),('Co66W19B15','1.5'),('Co62W24B14','1.5'),
      ('Co63W21B16','2.0'),('Co59W26B15','2.0'),('Co56W28B16','2.0'),('Co54W27B19','1.0')]
tab2=['Co63W21B16','Co60W23B17','Co69W17B14','Co65W22B13','Co56W28B16']
xrd=[('Co56W28B16','2.0'),('Co59W26B15','2.0'),('Co65W22B13','2.0'),
     ('Co63W21B16','2.0'),('Co62W24B14','1.5'),('Co67W16B17','1.5'),('Co66W16B15','1.5')]
def formula(t):return 'Co%dW%dB%d'%tuple(t)
# Vertices at top, lower left, lower right. Fractions in at.%, order Co W B.
V=np.array([(726,149,1),(118,1203,1),(1334,1203,1)])
Q=np.array([(52,40,8),(52,12,36),(80,12,8)])
def read_markers(delta=0):
    im=np.asarray(Image.open(IMG).convert('RGB'),dtype=int)
    # Independent numeric cross-check. For black-white symbols inspect central halves.
    coord=np.linalg.solve(V,Q)
    data=[]
    for n,(x,y,kind) in enumerate(symbols,1):
        co,w,b=[x,y,1]@coord
        t=np.round([co,w,b]).astype(int)
        assert sum(t)==100 and max(abs(t-[co,w,b]))<.06
        f=formula(t); m=key[kind]
        r,g,bl=im[y-23:y+24,x-23:x+24].transpose(2,0,1)
        if kind=='K':
            assert max(im[y,x+7,:])<80 and min(im[y,x-7,:])>175
            mask=(np.maximum.reduce([r,g,bl])<100)
            yp,xp=np.where(mask)
            cx=x+(max(xp)+min(xp))/2-23;cy=y+(max(yp)+min(yp))/2-23
        else:
            mask={'R':(r>150)&(g<90)&(bl<90),'G':(r<90)&(g>170)&(bl<100),'S':(bl>120)&(r<100)&(g<100)}[kind]
            yp,xp=np.where(mask)
            cx=x+xp.mean()-23;cy=y+yp.mean()-23
        autox=np.array([cx,cy,1])@coord
        assert max(abs(t-autox))<.15
        inside=(15<=t[1]<=30 and 11<=t[2]<=19)
        print(n,x,y,f,m,inside)
        data.append([n,x,y,kind,m,*np.round([co,w,b],6),*t,f,int(inside),round(cx,3),round(cy,3),round(max(abs(t-autox)),6)])
    save('calibration.csv','id px py marker Dmm Co_raw W_raw B_raw Co W B formula in_methods_range cx cy check_error_pp',data)
    return data
def observations(data):
    exact=[];bounds=[]; refs=[]
    for n,x,y,kind,m,_,_,_,co,w,b,f,inside,*_ in data:
        locator='p.2 Fig.1a (%d,%d)'%(x,y)
        note=name[kind]; src=SRC; asset='lai_map.png'
        if (f,m) in tab1:
            locator='p.4 Table 1 row %d; '%(tab1.index((f,m))+1)+locator
            src=LINK; asset='lai_tab1.png'
        if (f,m) in xrd:
            locator+='; Fig.1b trace %d'%(xrd.index((f,m))+1)
        if f in tab2:
            note+=', с. 6 табл. 2 строка %d подтверждает состав'%(tab2.index(f)+1)
        if f=='Co66W19B15':
            note+=', рис. 3a,b подтверждает W19. На рис. 1b нижняя подпись W16 даёт сумму 97'
        if f in ('Co63W21B16','Co56W28B16'):
            note+=', см. расхождение текста с. 4 и подписи к рис. 4 на с. 5'
        if not inside:note+=', вне номинального интервала §2'
        (bounds if kind=='K' else exact).append(['B-Co-W',f,m,locator,asset,src,note])
    assert len(exact)==17 and len(bounds)==8
    assert all(q in {(a[1],a[2]) for a in exact} for q in tab1+xrd[:-1])
    assert set(tab2)<={a[1] for a in exact}
    for tab,p,items,metric in [('Table 1',4,tab1,'dc'),('Fig.1b',2,xrd,'rod diameter'),('Table 2',6,[(f,'') for f in tab2],'no diameter column')]:
        for j,(f,m) in enumerate(items,1):
            refs.append([p,tab,j,f,metric,m,'ok' if any(r[1]==f for r in exact) else 'sum 97; not a separate observation'])
    hdr='system formula Dmm locator asset source comment'
    save('readings.csv',hdr,exact)
    save('censored.csv',hdr,bounds)
    save('other_panels.csv','page panel row formula variable Dmm status',refs)
if __name__=='__main__':
    sources()
    observations(read_markers())
