"""Dmax gain over random sampling of two alloys per system. Self-contained SVG."""
from html import escape

def figure(geo,per):
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="716" viewBox="0 0 1080 716" role="img" aria-labelledby="title desc">',
           '<title id="title">Две пробы в каждой системе R9</title>',
           '<desc id="desc">Изменение лучшего диаметра относительно случайного выбора двух составов. Самое большое снижение у Ward на Ce–Cu–Ga, на 5,75 мм.</desc>',
           '<rect width="1080" height="716" fill="#ffffff"/>',
           '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#17324a">']
    blue='#1264a3';red='#bd4b22';muted='#496074'
    def text(x,y,s,size=16,col='#17324a',weight=400,align='start'):
        parts.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{col}" text-anchor="{align}">{escape(s)}</text>')
    def line(x,y,x2,y2,color,width=1):
        parts.append(f'<line x1="{x:.2f}" y1="{y}" x2="{x2:.2f}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,index):
        if index:parts.append(f'<rect x="{x-5:.2f}" y="{y-5}" width="10" height="10" fill="{red}"/>')
        else:parts.append(f'<circle cx="{x:.2f}" cy="{y}" r="5" fill="{blue}"/>')
    def fmt(v):
        return (f'{v:+.2f}' if abs(v)>=.005 else '0.00').replace('.',',').replace('-','−')
    text(30,42,'Две пробы в каждой системе R9',28,weight=700)
    text(30,76,'На сколько миллиметров лучший диаметр отличается от ожидания при случайном выборе пары',17,muted)
    text(30,122,'Система',16,weight=700)
    text(191,122,'Точек',15,muted,align='middle')
    x=lambda d:645+68*d
    for d in (-6,-4,-2,0,1,2,3):
        text(x(d),122,str(d).replace('-','−'),15,muted,align='middle')
        line(x(d),137,x(d),638,'#889dad' if d==0 else '#e1e8ee',2 if d==0 else 1)
    for j,(a,name,col) in enumerate([(893,'H',blue),(978,'Ward',red)]):
        dot(a,116,j)
        text(a+14,122,name,16,col,700)
    for key,top,label in [('packing',138,'Номиналы подбирали с помощью топологической модели'),
                          ('other',367,'Остальные опубликованные серии')]:
        parts.append(f'<rect x="20" y="{top}" width="1040" height="33" fill="#eaf1f5"/>')
        text(30,top+23,label,16,weight=700)
        for i,r in enumerate(q for q in geo if q['panel']==key):
            s=r['system'];y=top+58+45*i
            text(30,y+6,s.replace('-','–'),16)
            text(191,y+6,str(r['n']),15,muted,align='middle')
            for j,(m,col,right) in enumerate([('H',blue,939),('D05_Ward',red,1042)]):
                gain=per['strict',m,s]['mm_gain'];level=y-7+14*j
                line(x(0),level,x(gain),level,col,2)
                dot(x(gain),level,j)
                text(right,y+6,fmt(gain),16,col,700,'end')
    line(30,650,1050,650,'#cfdae2')
    text(30,678,'Ноль соответствует среднему по всем парам без возвращения. Баллы взяты из режима strict.',15,muted)
    text(30,701,'Слева от нуля выбор уступает случайному. Сравнение ограничено составами, вошедшими в R9.',15,muted)
    return '\n'.join(parts+['</g></svg>',''])
