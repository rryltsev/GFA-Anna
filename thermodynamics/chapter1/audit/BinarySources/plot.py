"""Draw the chapter traces against their own archives. No model fit."""
from pathlib import Path
import csv, numpy as np
from compare import read, prediction
R=Path(__file__).resolve().parent
pts=read('curves.csv'); arch=read('archive_points.csv')
html=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 640" width="1220" height="640" role="img" aria-labelledby="title"><title id="title">Проверка графиков Миедемы по бинарным системам Cu–Zr и Ni–Zr</title><rect width="1220" height="640" fill="#fff"/><g font-family="Arial, sans-serif">']
def label(x,y,text,size=15,bold=False,anchor='start',color='#1c3243'):
    html.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">{text}</text>')
def line(xa,ya,xb,yb,color='#dbe4e8',width=1):
    html.append(f'<path d="M{xa} {ya} L{xb} {yb}" fill="none" stroke="{color}" stroke-width="{width}"/>')
def circle(x,y,r,c,fill='white',w=2):
    html.append(f'<circle cx="{x}" cy="{y}" r="{r}" stroke-width="{w}" stroke="{c}" fill="{fill}"/>')
def tab(x,y):
    html.append(f'<path d="M{x-6} {y-6} l12 12 M{x-6} {y+6} l12 -12" stroke="#af3051" stroke-width="3"/>')
label(56,42,'Миедема в главе 1  /  Два источника чисел и сводная таблица',25,True)
label(56,71,'Энтальпия смешения, кДж/моль атомов',17)
line(57,108,93,108,'#105778',4);label(104,113,'Рис. 1.3.21, оцифровка')
circle(344,108,4,'#49a792','#49a792');label(358,113,'Формула (1.1.40), P = 14,1')
circle(620,108,5,'#c27412');label(634,113,'Приложение А')
tab(818,108);label(833,113,'Табл. 1.3.21, эквиатомный состав')
for col,(s,limit,table) in enumerate([('Cu-Zr',25,-15.13),('Ni-Zr',50,-48.8)]):
    x0=82+575*col
    def X(x):return x0+x*508
    def Y(h):return 186-h/limit*326
    label(x0,161,s.replace('-','–'),21,True)
    for j in range(6):
        x=X(j/5);y=Y(-j*limit/5)
        line(x,186,x,512)
        line(x0,y,x0+508,y)
        label(x,537,('%.1f'%(j/5)).replace('.',','),14,False,'middle')
        label(x0-12,y+5,str(int(-j*limit/5)).replace('-','−'),14,False,'end')
    label(X(.5),566,'Атомная доля Zr',16,False,'middle')
    coords=' '.join(f"{X(float(r['xB'])):.2f},{Y(float(r['H_graph'])):.2f}" for r in pts if r['system']==s)
    html.append(f'<polyline points="{coords}" fill="none" stroke="#105778" stroke-width="3.3"/>')
    for t in np.arange(.05,.99,.05):circle(X(t),Y(prediction(s,t)),3.6,'white','#49a792',1)
    for r in arch:
        if r['system']==s:circle(X(float(r['xB'])),Y(float(r['M_archive'])),5.2,'#c27412','#fff',2.5)
    tab(X(.5),Y(table))
label(56,607,'Сравниваются значения разных расчётов. Экспериментальные данные в этот график не включены.',15,False,'start','#456173')
(R/'CuNiZr_binary.svg').write_text('\n'.join(html+['</g></svg>']),encoding='utf-8')
