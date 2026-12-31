"""Create an offline, accessible SVG from the 29-point Cu-Ni-Zr thermodynamic comparison.
Usage: python -B comparison.py [SNAPSHOT_OR_CSV] [--out FILE.svg]
Without an argument, use the audited snapshot in series26/latest_snapshot.txt.
"""
import argparse
import csv
from html import escape
from math import isclose, isfinite
from pathlib import Path
from statistics import fmean
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SERIES = HERE.parents[1]
INK, DIM, RULE = '#132739', '#42596c', '#dce4e9'
MD, EMPH = '#752791', '#8c5010'
MODELS = [
    ('GRACE', 'GRACE', MD, ''),
    ('CALPHAD_A', 'CALPHAD A', '#007c6e', ''),
    ('RK', 'Deffrennes RK', '#c05816', '11 5 2 5'),
    ('M_V2_Muggianu', 'Миедема V2', '#225daf', '9 6'),
]
FOCUS = (682, 681)
LEFT, RIGHT = 103, 1182
EXP = 'H_exp_nominal'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def data(path):
    if path is None:
        name = (SERIES/'latest_snapshot.txt').read_text(encoding='utf8').strip()
        path = SERIES/'snapshots'/name
    if path.is_dir():
        path = path/'qc'/'comparison29.csv'
    with path.open(encoding='utf-8-sig', newline='') as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == 29 and {int(r['id']) for r in rows} == set(range(657, 686)),
            'Expected the 29 distinct alloy IDs 657–685')
    for r in rows:
        rid = int(r['id'])
        require(r['complete_starts'] == '3' and r['GRACE'] and r['SEM_GRACE'],
                f'Incomplete GRACE estimate for {rid}')
        require(float(r['T_K']) == 1566 and r['coord'] == 'cell800',
                f'Wrong temperature or composition convention for {rid}')
        r['id'] = rid
        for field in ['Cu', 'Ni', 'Zr', EXP, 'SEM_GRACE', 'GRACE_minus_exp'] + [m[0] for m in MODELS]:
            r[field] = float(r[field])
            require(isfinite(r[field]), f'Nonfinite {field} for {rid}')
        require(isclose(sum(r[k] for k in ('Cu','Ni','Zr')), 1.0, abs_tol=1e-9)
                and all(0 < r[k] < 1 and isclose(800*r[k], round(800*r[k]), abs_tol=1e-9)
                        for k in ('Cu','Ni','Zr')), f'Wrong atom counts for {rid}')
        require(isclose(r['GRACE'] - r[EXP], r['GRACE_minus_exp'], abs_tol=1e-8)
                and r['SEM_GRACE'] >= 0, f'Check residual or SEM for {rid}')
    return sorted(rows, key=lambda r: r['Cu'])


def fmt(v, n=2):
    return f'{v:.{n}f}'.replace('.', ',').replace('-', '−')


def x(r):
    return LEFT + (r['Cu'] - .50) * 2 * (RIGHT - LEFT)


def draw(rows):
    title = 'Энтальпия смешения Cu–Ni–Zr при 1566 К'
    desc = ('Сопоставление 29 калориметрических измерений и четырёх моделей. '
            'Вверху показаны энтальпии, внизу — разности расчёта и опыта. '
            'Отмечены составы № 681 и 682. Единицы — кДж на моль атомов.')
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1240 1040" width="1240" height="1040" '
        'role="img" aria-labelledby="chart-title chart-desc" font-family="Arial, sans-serif">',
        f'<title id="chart-title">{title}</title><desc id="chart-desc">{desc}</desc>',
        '<rect width="1240" height="1040" fill="white"/>',
    ]
    add = parts.append

    def text(a,b,label,size=18,color=INK,weight=400,align='start'):
        add(f'<text x="{a:.2f}" y="{b:.2f}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{align}" fill="{color}">{escape(label)}</text>')

    def line(a,b,c,d,col=RULE,w=1,dash=''):
        add(f'<path d="M {a:.2f} {b:.2f} L {c:.2f} {d:.2f}" stroke="{col}" '
            f'stroke-width="{w}" stroke-dasharray="{dash or "none"}" fill="none"/>')

    def dot(a,b,diamond=False):
        if diamond:
            add(f'<path d="M {a:.2f} {b-6.5:.2f} l 6.5 6.5 -6.5 6.5 -6.5 -6.5 Z" '
                f'fill="white" stroke="{MD}" stroke-width="2.6"/>')
        else:
            add(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="4.9" fill="{INK}" stroke="white" stroke-width="1.3"/>')

    focus = {r['id']:x(r) for r in rows if r['id'] in FOCUS}
    text(52,50,title,34,INK,700)
    text(52,86,'Номинальный разрез Ni₀,₃₆Zr₀,₆₄–Cu     ·     29 составов     ·     3 независимых запуска МД на состав',21,DIM)
    line(52,111,RIGHT,111,'#becdd7',1.3)
    for lo,hi,t,b,ticks,label,residual in [
        (-25,0,179,554,range(-25,1,5),'а)  Энтальпия смешения ΔH, кДж/моль атомов',False),
        (-4.3,3.3,627,875,range(-4,4),'б)  Отклонение от опыта, кДж/моль атомов',True)
    ]:
        text(54,t-29,label,22,INK,700)
        if residual:
            text(RIGHT,t-29,'Расчёт минус эксперимент',18,DIM,400,'end')
        def y(v):
            require(lo <= v <= hi, f'Unplotted value {v}, change y scale')
            return b - (v-lo)/(hi-lo)*(b-t)
        for rid,a in focus.items():
            add(f'<rect x="{a-11:.2f}" y="{t}" width="22" height="{b-t}" fill="#fff1d8"/>')
            line(a,t,a,b,'#bb8535',1.2,'3 5')
            if not residual:
                d = -1 if rid == 682 else 1
                line(a,t,a+d*10,t-12,'#a36722',1.2)
                text(a+d*13,t-7,'№ '+str(rid),16,EMPH,700,'end' if d < 0 else 'start')
        for j in range(11):
            a = LEFT + (RIGHT-LEFT)*j/10
            line(a,t,a,b)
            if residual:
                text(a,b+29,str(50+5*j),18,DIM,400,'middle')
        for val in ticks:
            yy = y(val)
            line(LEFT,yy,RIGHT,yy,'#566d7e' if val==0 else RULE,1.7 if val==0 else 1)
            text(LEFT-16,yy+6,fmt(val,0),18,DIM,400,'end')

        def value(r,key):
            return r[key] - (r[EXP] if residual else 0.0)

        for key,name,col,dash in reversed(MODELS):
            if key == 'GRACE' and not residual:
                continue
            pts = ' '.join(f'{x(r):.2f},{y(value(r,key)):.2f}' for r in rows)
            add(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-linejoin="round" '
                f'stroke-width="{1.8 if key=="GRACE" else 2.9}" stroke-dasharray="{dash or "none"}"/>')
        for r in rows:
            a = x(r)
            if not residual:
                dot(a,y(r[EXP]))
            v = value(r,'GRACE')
            if residual:
                # Vertical bars on a ±1 SEM scale apply only to the MD estimate.
                err = r['SEM_GRACE']
                line(a,y(v-err),a,y(v+err),MD,2.1)
                for limit in (v-err,v+err):
                    line(a-3,y(limit),a+3,y(limit),MD,1.6)
            else:
                dot(a,y(v),True)
        if not residual:
            # The data occupy the upper right. Recheck before placing the legend.
            for r in rows:
                if x(r) >= 779:
                    require(max(y(r[k]) for k in [EXP]+[m[0] for m in MODELS]) < 335, 'Legend intersects data')
            add('<rect x="783" y="340" width="385" height="201" fill="#f7fafc" stroke="#d3dfe8"/>')
            text(805,369,'Серия',17,DIM,700)
            text(1147,369,'MAE, кДж/моль атомов',17,DIM,700,'end')
            line(802,379,1148,379,'#cad8e2')
            dot(830,395)
            text(868,401,'Эксперимент',18)
            text(1147,401,'—',18,DIM,400,'end')
            for idx,(key,name,col,dash) in enumerate(MODELS):
                yy = 427+idx*31
                if key == 'GRACE':
                    dot(830,yy,True)
                else:
                    line(806,yy,854,yy,col,3,dash)
                text(868,yy+6,name,18)
                text(1147,yy+6,fmt(fmean(abs(r[key]-r[EXP]) for r in rows),3),18,INK,700,'end')
        for j,r in enumerate(rows):
            # Transparent hit areas are divided halfway between adjacent compositions.
            a = max(x(r)-19, (x(r)+x(rows[j-1]))/2 if j else LEFT)
            c = min(x(r)+19, (x(r)+x(rows[j+1]))/2 if j+1<len(rows) else RIGHT)
            require(c>a, 'Duplicate or out-of-range x value')
            tip = [f'№ {r["id"]} · {r["code"]}', 'Cu / Ni / Zr, ат. %  '+
                   ' / '.join(fmt(r[k]*100,3) for k in ('Cu','Ni','Zr')),
                   ('Расчёт минус опыт' if residual else 'ΔH смешения') + ', кДж/моль атомов']
            if not residual:
                tip.append('Опыт  '+fmt(r[EXP],1))
            for key,name,col,dash in MODELS:
                tail = ' ± '+fmt(r['SEM_GRACE'],3)+' (SEM)' if key=='GRACE' else ''
                tip.append(name+'  '+fmt(value(r,key),3)+tail)
            add(f'<rect x="{a:.2f}" y="{t}" width="{c-a:.2f}" height="{b-t}" fill="transparent">'
                '<title>'+escape(chr(10).join(tip))+'</title></rect>')
    text((LEFT+RIGHT)/2,938,'Содержание Cu в расчётной ячейке, ат. %',21,INK,700,'middle')
    line(52,956,RIGHT,956,'#becdd7',1.3)
    text(52,985,'Модели рассчитаны для ячеек из 800 атомов. Измерения относятся к номинальному разрезу.',18,DIM)
    text(52,1014,'Отрезки на графике (б) показывают ±1 стандартную ошибку GRACE. MAE — средняя абсолютная ошибка по 29 точкам.',18,DIM)
    add('</svg>')
    result = '\n'.join(parts)+'\n'
    ET.fromstring(result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot_or_csv', type=Path, nargs='?')
    parser.add_argument('--out', type=Path, default=HERE/'CuNiZr_29.svg')
    args = parser.parse_args()
    svg = draw(data(args.snapshot_or_csv))
    args.out.write_bytes(svg.encode('utf-8'))
    print(args.out)
