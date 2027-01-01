"""Reproduce the pure-element diagnostic plot from all 6 complete pilot trajectories."""
from verify_structure import *
import xml.etree.ElementTree as ET
R=D/'review'
a=[]
def put(s):a.append(s)
def label(x,y,s,size=15,color='#1C3042',weight=400,align='start'):
    put(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{align}">{s}</text>')
def line(x,y,u,v,c='#d8e2ea',w=1):
    put(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}"/>')
def curve(xy,c='#0f766e',w=2):
    pts=' '.join(f'{x:.2f},{y:.2f}' for x,y in xy)
    put(f'<polyline points="{pts}" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" fill="none"/>')
def panel(x,y,name,xticks,yticks,w=444,h=225):
    label(x-10,y-23,name,18,weight=600)
    X=lambda t:x+w*(t-xticks[0])/(xticks[-1]-xticks[0])
    Y=lambda t:y+h-h*(t-yticks[0])/(yticks[-1]-yticks[0])
    fmt=lambda v:f'{v:g}'.replace('.',',')
    for t in yticks:
        line(x,Y(t),x+w,Y(t))
        label(x-12,Y(t)+5,fmt(t),14,'#475971',align='end')
    for t in xticks:
        line(X(t),y+h,X(t),y+h+5,'#8ea0b1')
        label(X(t),y+h+23,fmt(t),14,'#475971',align='middle')
    return X,Y
put('<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="820" viewBox="0 0 1120 820" font-family="Segoe UI, Arial, sans-serif">')
put('<rect width="1120" height="820" fill="#ffffff"/>')
label(48,47,'Чистые Ni и Zr при 1565 К',29,weight=700)
label(48,78,'Расплавы после охлаждения с 3200 К   /   800 атомов   /   по 3 независимых старта   /   50–80 пс',17,'#42546A')
X,Y=panel(86,158,'Средний квадрат смещения, Å²',[0,2,4,6,8,10],[0,5,10,15,20])
U,V=panel(612,158,'Память о положении атома, Fₛ',[0,1,2,3,4,5],[0,.25,.5,.75,1])
for x in [308,834]:label(x,434,'Временной интервал, пс',15,'#42546A',align='middle')
label(48,477,'Самый крупный упорядоченный кластер по q₆',18,weight=600)
label(1056,477,'Максимум по трём стартам',14,'#42546A',align='end')
colors=['#087c77','#ba5317']
results=[]
for pos,(element,c) in enumerate(zip(['Ni','Zr'],colors)):
    x=849+pos*112
    line(x,40,x+30,40,c,4)
    label(x+40,46,element,19,c,700)
    entry='REF-'+element+'-1565'
    arr=[]
    for replica in (1,2,3):
        info=read(OUT/f'{entry}_r{replica}.json')
        p=SRC/entry/f'r{replica}'/'frames.npz'
        assert info['cache']['hashes']['frames.npz']==sha(p)
        with np.load(p,allow_pickle=False)as f:
            q=f['frac'][500:]
            cell=f['cell'][500:].mean(axis=0)
        ell=(np.linalg.det(cell)/800)**(1/3)
        points=[(0.,0.,1.)]
        for n in list(range(1,11))+list(range(12,51,2))+list(range(55,101,5)):
            v=(q[n:]-q[:-n])@cell
            v-=v.mean(axis=1,keepdims=True)
            dist2=np.einsum('ijk,ijk->ij',v,v)
            points.append((n/10,dist2.mean(),np.sinc(7*np.sqrt(dist2)/(ell*np.pi)).mean()))
        assert abs(points[-1][1]-info['row']['msd10'])<1e-8
        d,=[r for r in table(R/'diffraction/summary.csv')if r['run']==entry+'-r'+str(replica)]
        assert abs(points[-1][2]-float(d['Fs_10000fs']))<1e-7
        results.extend(dict(element=element,replica=replica,lag_ps=t,msd_A2=m,Fs=f)for t,m,f in points)
        curve([(X(t),Y(m))for t,m,f in points],c,1.9)
        curve([(U(t),V(f))for t,m,f in points if t<=5],c,1.9)
        arr.append([r['largest_coherent_cluster']for r in info['order'] if r['step']>=50000])
    vals=np.max(arr,axis=0)
    assert len(vals)==151
    y=510+pos*106
    label(49,y+43,element,18,c,600)
    for n in [0,4,8]:
        line(112,y+9*(8-n),1056,y+9*(8-n))
        label(102,y+9*(8-n)+5,str(n),14,'#475971',align='end')
    for j,v in enumerate(vals):
        x=112+944*j/150
        if v:line(x,y+72,x,y+72-v*9,c,4)
for i in range(7):
    label(112+944*i/6,712,str(50+5*i),14,'#475971',align='middle')
label(584,739,'Время от начала расчёта, пс',15,'#42546A',align='middle')
label(47,776,'Вверху каждая кривая соответствует одному старту. Внизу показано число атомов с шагом 0,2 пс.',15,'#42546A')
label(47,801,'GRACE-2L-OMAT-large-ft-AM   /   NPT   /   UMT 21591458',14,'#56687A')
put('</svg>')
svg='\n'.join(a)
ET.fromstring(svg)
save(R/'reference_mobility.csv',results)
(R/'Ni-Zr.svg').write_text(svg,encoding='utf8')
print(len(results),'cross-checked points, 6 trajectories')
