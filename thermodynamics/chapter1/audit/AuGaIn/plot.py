"""Draw the two C54 sections from the local measurement tables. Python stdlib."""
from collections import Counter
from math import isclose
from xml.etree import ElementTree as ET
from calculate import OUT, TEMPS, METHODS, EL, read, predict

W, H = 1590, 1200
ink, dim, grid = '#172d43', '#445f74', '#d7e1e9'
styles = {
    'C3': ('CALPHAD C3', '#007c6c', 3.4, ''),
    'C2': ('CALPHAD C2', '#ba4e1c', 3.0, '11 6'),
    'M_V2': ('Миедема V2', '#8c3ba5', 2.9, '3 5'),
    'D_V2_RK': ('Deffrennes V2 RK', '#2961be', 2.9, '15 5 3 5'),
}
assert set(styles) == set(METHODS)
panels = [('published120.csv', 'In', 'Au', 'Ga', 3, 114),
          ('cross_section.csv', 'Au', 'Ga', 'In', 4, 128)]
root = ET.Element('svg', xmlns='http://www.w3.org/2000/svg', width=str(W), height=str(H),
                  viewBox=f'0 0 {W} {H}', **{'font-family':'Arial, sans-serif'})
ET.SubElement(root, 'title').text = 'Интегральная энтальпия смешения расплавов Au–Ga–In'
ET.SubElement(root, 'desc').text = ('Два разреза, в каждом три температуры. '
    'Линии показаны в диапазоне измерений. Точки сопровождаются опубликованными '
    'неопределённостями. Шаги 0 исключены.')
ET.SubElement(root, 'rect', x='0', y='0', width=str(W), height=str(H), fill='white')


def text(x, y, label, size=18, color=ink, bold=False, anchor='start'):
    ET.SubElement(root, 'text', x=str(x), y=str(y), fill=color,
                  **{'font-weight':'700' if bold else '400', 'font-size':str(size),
                     'text-anchor':anchor}).text = label


def line(x,y,u,v,color=grid,width=1.1):
    ET.SubElement(root,'line',x1=f'{x:.2f}',y1=f'{y:.2f}',x2=f'{u:.2f}',y2=f'{v:.2f}',
                  stroke=color,**{'stroke-width':str(width)})


def curve(key, coords):
    label,color,width,dashes = styles[key]
    pts = ' '.join(f'{x:.2f},{y:.2f}' for x,y in coords)
    shape = ET.SubElement(root, 'polyline', points=pts, fill='none', stroke=color,
                   **{'stroke-width':str(width),'stroke-linejoin':'round',
                      'stroke-linecap':'round','stroke-dasharray':dashes or 'none'})
    ET.SubElement(shape,'title').text = label


def marker(x, y, series, desc, size=1):
    group = ET.SubElement(root, 'g')
    ET.SubElement(group,'title').text = desc
    if series == 'I':
        ET.SubElement(group,'circle',cx=f'{x:.2f}',cy=f'{y:.2f}',r=str(4.15*size),
                      fill=ink, stroke='white', **{'stroke-width':'1.15'})
    else:
        assert series == 'II'
        r=4.6*size
        pts=' '.join(f'{a:.2f},{b:.2f}' for a,b in [(x,y-r),(x+r,y),(x,y+r),(x-r,y)])
        ET.SubElement(group,'polygon',points=pts,fill='white',stroke=ink,**{'stroke-width':'1.8'})


def fmt(v,places=3):
    return f'{v:.{places}f}'.replace('.',',').replace('-','−')


def make_panel(group, T, el, left, top):
    width, height = 445, 331
    bottom = top+height
    def X(x):return left+width*(x-.05)/.80
    def Y(h):return top-height*h/20
    counts=Counter(r['series'] for r in group)
    text(left, top-15, f'{T} К',22,ink,True)
    head=',  '.join(f'{s} (n = {counts[s]})' for s in ('I','II') if counts[s])
    text(left+width,top-15,head,16,dim,anchor='end')
    for v in range(0,-21,-4):
        line(left,Y(v),left+width,Y(v))
        text(left-12,Y(v)+6,fmt(v,0),16,dim,anchor='end')
    for v in range(10,81,10):
        xx=X(v/100)
        line(xx,top,xx,bottom)
        text(xx,bottom+23,str(v),16,dim,anchor='middle')
    line(left,top,left,bottom,'#93aab8',1.4)
    line(left,bottom,left+width,bottom,'#93aab8',1.4)

    # The model domain is the union of measured series at this temperature.
    xs = sorted(float(r['x_'+el]) for r in group)
    assert .05<xs[0]<xs[-1]<.85
    points={key:[] for key in styles}
    for i in range(321):
        z = xs[0] + (xs[-1]-xs[0])*i/320
        estimate = predict(tuple(z if e==el else (1-z)/2 for e in EL),T)
        for key in points:
            assert -20<estimate[key]<0
            points[key].append((X(z),Y(estimate[key])))
    for key in ('M_V2','D_V2_RK','C2','C3'):
        curve(key,points[key])

    dots=[]
    for r in group:
        x,h,u = float(r['x_'+el]),float(r['H_exp']),float(r['u_exp'])
        p = predict(tuple(float(r['x_'+e]) for e in EL),T)
        assert all(isclose(p[k],float(r[k]),abs_tol=1e-9) for k in METHODS)
        assert -20<h-u<h+u<0
        a,b = X(x),Y(h)
        line(a,Y(h-u),a,Y(h+u),ink,1.25)
        for v in [h-u,h+u]:
            line(a-2.35,Y(v),a+2.35,Y(v),ink,1.15)
        title = (f'C54   {r["id"]}   Серия {r["series"]}   {T} К   {el} {fmt(100*x,2)} ат.%'
                 f'   ΔH = {fmt(h)} ± {fmt(u)} кДж/моль атомов\n'
                 + '   '.join(f'{styles[k][0]} {fmt(p[k])}' for k in styles))
        dots.append((a,b,r['series'],title))
    for dot in dots:
        marker(*dot)


def main():
    text(50,51,'Au–Ga–In. Энтальпия смешения жидких сплавов',34,ink,True)
    text(50,85,'Интегральная ΔH, кДж/моль атомов',21,dim)
    for s,x in [('I',59),('II',297)]:
        marker(x,130,s,'C54, серия '+s,1.4)
        text(x+17,136,'C54, серия '+s,19)
    for x,key in zip([527,780,1032,1276],styles):
        curve(key,[(x,130),(x+43,130)])
        text(x+55,136,styles[key][0],19)
    line(50,161,1540,161,'#bfced8',1.5)
    seen=[]
    for j,(file,el,a,b,table,n) in enumerate(panels):
        data=read(OUT/file)
        assert all((r['kind']=='ternary')==(int(r['step'])>0) for r in data)
        rows=[r for r in data if r['kind']=='ternary']
        assert len(rows)==n
        assert all(r['x_'+a]==r['x_'+b] for r in rows)
        seen.extend((int(r['T_K']),*(float(r['x_'+e]) for e in EL)) for r in rows)
        y=201+465*j
        text(50,y,f'Содержание {el}, ат.%',23,ink,True)
        text(346,y,f'x({a}) = x({b})',20,dim)
        text(1540,y,f'C54, таблица {table}, {n} измерений',18,dim,anchor='end')
        for k,T in enumerate(TEMPS):
            selected=[r for r in rows if int(r['T_K'])==T]
            make_panel(selected,T,el,82+506*k,y+53)
    assert len(seen)==242 and len(set(seen))==241
    line(50,1100,1540,1100,'#bfced8',1.5)
    text(50,1130,'C3 учитывает тройное взаимодействие. В C2 сохранены только бинарные вклады. Линии ограничены диапазоном измерений.',17,dim)
    text(50,1156,'Вертикальные отрезки показывают ±u(ΔH) по данным авторов. Нулевые шаги исключены. При 1223 К в таблице 4 есть только серия I.',17,dim)
    text(50,1182,'C54    D. Jendrzejczyk-Handzlik, P. Handzlik. Journal of Molecular Liquids 301 (2020) 112439. DOI 10.1016/j.molliq.2019.112439. CC BY 4.0.',16,dim)
    ET.indent(root)
    (OUT/'sections.svg').write_bytes(ET.tostring(root,encoding='utf-8',xml_declaration=True))


if __name__=='__main__':
    main()
