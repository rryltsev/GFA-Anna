"""Offline SVG with pointwise tooltips for the Cu–Ni–Zr cut at 1566 K."""
from pathlib import Path
import csv
from html import escape
from xml.etree import ElementTree
ROOT=Path(__file__).resolve().parent
def read(name):
    with (ROOT/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
rows=sorted(read('snapshots/20261231T054753Z/qc/comparison29.csv'),key=lambda r:float(r['Cu']))
md=[r for r in rows if r['phase_review']=='pilot_reviewed']
chapter={r['id']:r for r in read('../final_review/chapter.csv')}
assert len(rows)==29 and len(md)==3
for r in md:
    c=chapter[r['id']]
    assert r['complete_starts']=='3' and abs(int(c['N_Cu'])/800-float(r['Cu']))<1e-10
    for field in ('GRACE','SEM_GRACE','H_exp_nominal'):
        assert abs(float(r[field])-float(c[field]))<1e-9
ink='#15263c'; muted='#53657c';grid='#d8e2e9'
models=[('M_chapter','Миедема, глава','#bf4d22'),('M_V2_Muggianu','Миедема, V2 + Муггиану','#9d6983'),
        ('CALPHAD_A','CALPHAD A','#007a67'),('RK','Deffrennes RK','#2866c2')]
violet='#6326ac'
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1180 908" width="1180" height="908" font-family="Arial, sans-serif">',
     '<title>Cu–Ni–Zr при 1566 К. Энтальпия смешения и остатки моделей.</title>',
     '<rect width="1180" height="908" fill="white"/>']
def txt(x,y,s,size=17,c=ink,b=400,a='start'):
    svg.append(f'<text x="{x}" y="{y}" fill="{c}" text-anchor="{a}" font-size="{size}" font-weight="{b}">{escape(s)}</text>')
def line(x,y,u,v,c=grid,w=1,d=''):
    svg.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d or "none"}"/>')
def point(x,y,label,c,r,diamond=False):
    shape=f'path d="M{x},{y-r}l{r},{r}l{-r},{r}l{-r},{-r}Z"' if diamond else f'circle cx="{x}" cy="{y}" r="{r}"'
    svg.append(f'<{shape} stroke="white" stroke-width="1.4" fill="{c}"><title>{escape(label)}</title></{"path" if diamond else "circle"}>')
def fmt(x,n=2):return f'{x:.{n}f}'.replace('.',',').replace('-','−')
def X(r):return 90+1030*(float(r['Cu'])-.5)/.5
txt(55,47,'Cu–Ni–Zr при 1566 К',32,ink,700)
txt(55,80,'x(Ni) / [x(Ni) + x(Zr)] = 0,36    ·    29 шагов калориметрии    ·    кДж/моль атомов',19,muted)
point(67,118,'Эксперимент',ink,5.5);txt(81,124,'Опыт',16)
for k,((m,label,c),xx) in enumerate(zip(models,(163,365,635,802))):
    line(xx,118,xx+27,118,c,3,'6 4' if k==1 else '');txt(xx+36,124,label,16)
point(1007,118,'Три реплики',violet,9,True);txt(1023,124,'GRACE  ·  3/3',16)
for panel,(top,bottom,hi,lo,labels,title) in enumerate([(195,500,0,-26,[0,-5,-10,-15,-20,-25],'Энтальпия смешения ΔH'),(587,780,3,-5,[3,2,1,0,-1,-2,-3,-4,-5],'Отклонение от опыта  ·  расчёт минус измерение')]):
    txt(55,top-29,title,21,ink,600)
    def Y(y):return top+(hi-y)/(hi-lo)*(bottom-top)
    for f in labels:
        line(90,Y(f),1120,Y(f),muted if f==0 else grid,1.5 if f==0 else 1)
        txt(78,Y(f)+5,fmt(f,0),15,muted,400,'end')
    for k in range(11):
        xx=90+103*k
        line(xx,top,xx,bottom,grid,.8)
        if panel:txt(xx,804,str(50+k*5),16,muted,400,'middle')
    for row in md:
        xx=X(row)
        line(xx,top,xx,bottom,'#9a85bf',1.1,'3 4')
        if not panel:txt(xx,top-10,'№ '+row['id'],15,violet,600,'middle')
    for k,(m,label,c) in enumerate(models):
        def estimate(r):return float(r[m])-panel*float(r['H_exp_nominal'])
        pts=' '.join(f'{X(r):.3f},{Y(estimate(r)):.3f}' for r in rows)
        dash='7 4' if k==1 else 'none'
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-linejoin="round" stroke-width="2.6" stroke-dasharray="{dash}"/>')
        for r in rows:
            v=estimate(r)
            svg.append(f'<circle cx="{X(r)}" cy="{Y(v)}" r="4" fill="transparent"><title>{r["code"]} · {label} · {fmt(v,3)}</title></circle>')
    if not panel:
        for r in rows:point(X(r),Y(float(r['H_exp_nominal'])),r['code']+' · '+fmt(float(r['H_exp_nominal'])),ink,4.4)
    for r in md:
        v=float(r['GRACE'])-panel*float(r['H_exp_nominal'])
        point(X(r),Y(v),'№ '+r['id']+' · GRACE · '+fmt(v,3)+' ± '+fmt(float(r["SEM_GRACE"]),3),violet,8.5,True)
txt(605,831,'Концентрация Cu, ат.%',17,ink,600,'middle')
txt(55,863,'Все прогнозы рассчитаны для ячеек на 800 атомов. Экспериментальные значения относятся к номинальному разрезу.',16,muted)
txt(55,888,'Ромбы показывают средние трёх реплик GRACE. Стандартная ошибка от 0,061 до 0,090 кДж/моль атомов.',16,muted)
svg.append('</svg>')
text='\n'.join(svg)
ElementTree.fromstring(text)
(ROOT/'pilot_1566K.svg').write_text(text,encoding='utf-8')
