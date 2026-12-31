"""Standalone vector illustration calculated from the fixed 9-row comparison."""
import csv
from pathlib import Path
from html import escape
p=Path(__file__).resolve().parent/'results'
with (p/'revised94.csv').open(encoding='utf8') as fp:
    rows=[r for r in csv.DictReader(fp) if r['GRACE']]
rows.sort(key=lambda r:float(r['xB']))
assert len(rows)==9 and all(r['pair']=='Cu-In' and float(r['T'])==1229 for r in rows)
def f(y):return f'{y:g}'.replace('.',',').replace('-','−')
def X(x):return 103+(x-.15)*930
def Y(y):return 145+(4.5-y)*47
ink='#172E47'
doc=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1250 786" width="1250" height="786" role="img" aria-labelledby="title desc">
<title id="title">Энтальпия смешения жидкого Cu–In при 1229 К</title>
<desc id="desc">Девять совпадающих составов. Эксперимент и CALPHAD меняют знак между 60 и 70 ат.% In. GRACE и Миедема V2 дают положительные значения, RK и Миедема главы отрицательные.</desc>
<style>text{font-family:Arial,Helvetica,sans-serif;fill:#172e47} line,path,polyline{stroke-linejoin:round;stroke-linecap:round}</style>
<rect width="1250" height="786" fill="#fff"/>''']
def txt(x,y,v,size=18,weight=400,anchor='start',color=ink):
    doc.append(f'<text x="{x}" y="{y}" style="fill:{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{escape(v)}</text>')
def line(x,y,a,b,c,w=1,dash='none'):
    doc.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{dash}"/>')
def marker(x,y,c,mode):
    if mode=='diamond':
        doc.append(f'<path d="M{x} {y-8}l8 8 -8 8 -8 -8Z" fill="white" stroke="{c}" stroke-width="2.4"/>')
    elif mode=='square':
        doc.append(f'<rect x="{x-4.3}" y="{y-4.3}" width="8.6" height="8.6" fill="{c}" stroke="#fff"/>')
    else:
        doc.append(f'<circle cx="{x}" cy="{y}" r="{5.4 if mode=="exp" else 4.4}" stroke="{c}" stroke-width="2" fill="{c if mode=="exp" else "white"}"/>')
txt(56,53,'Энтальпия смешения Cu–In при 1229 К',33,700)
txt(56,89,'Девять составов с совпадающими долями и номинальными температурами в архиве и таблице опыта.',19,400,color='#425D75')
txt(103,132,'ΔH, кДж/моль атомов',17,700)
doc.append(f'<rect x="{X(.6)}" y="145" width="93" height="517" fill="#FFF5DC"/>')
for v in range(-6,5):
    line(103,Y(v),847,Y(v), '#607387' if v==0 else '#d8e0e7',1.7 if v==0 else 1)
    txt(86,Y(v)+6,f(v),17,400,'end')
for x in range(20,91,10):
    line(X(x/100),662,X(x/100),669,'#73879b')
    txt(X(x/100),691,str(x),17,400,'middle')
txt(475,723,'Доля In, ат.%',18,700,'middle')
leg=[('reference','Опыт',ink,'exp','none'),('CALPHAD','CALPHAD','#118267','diamond','none'),
     ('GRACE','GRACE','#1751b0','square','none'),('RK','Deffrennes RK','#853eab','square','6 5'),
     ('M_archive','Миедема главы','#bc481e','circle','none'),('V2','Миедема V2','#9b6700','circle','10 4')]
for i,(k,name,c,mode,dash) in enumerate(leg):
    y=182+45*i
    if k!='reference':line(891,y,943,y,c,2.7,dash)
    marker(917,y,c,mode)
    txt(960,y+6,name,19,600)
for k,name,c,mode,dash in reversed(leg):
    pts=[(X(float(r['xB'])),Y(float(r[k]))) for r in rows]
    if k!='reference':
        coords=' '.join(f'{x:g},{y:g}' for x,y in pts)
        doc.append(f'<polyline points="{coords}" fill="none" stroke="{c}" stroke-width="2.7" stroke-dasharray="{dash}"/>')
    for (x,y),r in zip(pts,rows):
        doc.append(f'<g><title>{name} · {f(100*float(r["xB"]))} ат.% In · {f(round(float(r[k]),4))} кДж/моль</title>')
        marker(x,y,c,mode)
        doc.append('</g>')
line(890,448,1195,448,'#cbd6df')
txt(890,493,'Смена знака ΔH',21,700)
for i,s in enumerate(['При 60 ат.% In опыт даёт','−0,222 кДж/моль атомов,','при 70 ат.% In уже +0,322.','Этот переход воспроизводит','только CALPHAD.']):
    txt(890,529+i*29,s,18)
txt(56,764,'Kang и Castanet (1977), табл. 1. Линии соединяют расчётные точки. Для GRACE приведены архивные значения.',16,400,color='#425D75')
doc.append('</svg>')
(p/'CuIn_1229K.svg').write_text('\n'.join(doc)+'\n',encoding='utf8',newline='\n')
