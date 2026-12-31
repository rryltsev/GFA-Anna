"""Рисунок по 59 точкам архива. Python 3.9+, только стандартная библиотека."""
from collections import defaultdict
from decimal import Decimal as D
from pathlib import Path
from xml.etree import ElementTree as ET
import csv
import re

BASE = Path(__file__).resolve().parent
W, H = 1880, 1160
INK, DIM, GRID = '#132c42', '#415b70', '#d8e1e9'
CAL, RK = '#006d78', '#c04c1a'
TWO, EDGE = '#99254c', '#6442a0'

# Source tables give normalized section ratios. Only the archive subset is shown.
SYSTEMS = [
    ('Y-Al-Ga', 'C51', '10.1016/j.jct.2005.11.002', '1750',
     ('0.15', '0.30', '0.50', '0.70', '0.85'), (6, 6, 6, 6, 6)),
    ('Y-Ga-Ge', 'C52', '10.1016/j.tca.2005.08.004', '1760',
     ('0.15', '0.40', '0.50', '0.70'), (8, 7, 7, 7)),
]
FLAGS = {738: 'model_two_phase', 739: 'model_two_phase|near_break',
         746: 'near_break', 753: 'near_break', 760: 'experimental_boundary'}


def read(path):
    with (BASE/path).open(encoding='utf-8-sig', newline='') as f:
        data = list(csv.DictReader(f))
    assert len(data) == 59 and {int(r['id']) for r in data} == set(range(702, 761))
    return {int(r['id']): r for r in data}


def load():
    obs, calc = read('input/observations.csv'), read('results/calc.csv')
    groups = defaultdict(list)
    for i, o in obs.items():
        r = calc[i]
        assert all(o[k] == r[k] for k in ('source', 'system', 'x', 'T_K'))
        assert (D(o['H_kJ_mol']), D(o['plusminus'])) == (D(r['H_exp']), D(r['reported_pm']))
        assert r['status'] == FLAGS.get(i, 'screened')
        if i in (738, 739):
            assert set(r['phase_C2'].split('+')) == {'GEY_B33', 'LIQUID'}
        spec = next(s for s in SYSTEMS if s[0] == o['system'])
        sys, source, doi, temp, ratios, counts = spec
        assert (o['source'], o['url'], o['T_K']) == (source, 'https://doi.org/'+doi, temp)
        y, a, b = sys.split('-')
        x = {k: D(v) for k, v in re.findall(r'([A-Z][a-z]?)\s+([0-9.]+)', o['x'])}
        assert set(x) == {y, a, b} and sum(x.values()) == 1
        ratio = x[a]/(x[a]+x[b])
        loc = re.fullmatch(r'Табл\. 7, xY = ([0-9.]+), (.*?) = ([0-9.]+)', o['location'])
        assert loc and (D(loc[1]), loc[2], D(loc[3])) == (x[y], f'{a}/({a}+{b})', ratio)
        groups[sys, ratio].append((float(x[y]), i, r))
    for sys, _, _, _, ratios, counts in SYSTEMS:
        for q, n in zip(ratios, counts):
            rows = groups[sys, D(q)]
            rows.sort()
            assert len(rows) == n
            step = 10 if sys == 'Y-Al-Ga' else 20
            assert [x for x, _, _ in rows] == [i/step for i in range(1, n+1)]
    return groups


def el(parent, tag, **attrs):
    def attr(v):
        return f'{v:.3f}'.rstrip('0').rstrip('.') if isinstance(v, float) else str(v)
    return ET.SubElement(parent, tag, {k.replace('_', '-'): attr(v) for k, v in attrs.items()})


def label(p, x, y, text, size=21, color=INK, weight=400, anchor='start', **attrs):
    el(p, 'text', x=x, y=y, font_size=size, font_weight=weight, fill=color,
       text_anchor=anchor, **attrs).text = text


def line(p, x1, y1, x2, y2, color=GRID, width=1.3, **attrs):
    el(p, 'line', x1=x1, y1=y1, x2=x2, y2=y2, stroke=color, stroke_width=width, **attrs)


def symbol(p, x, y, key=0, pm=0):
    color = {0: INK, 1: TWO, 2: EDGE, 3: EDGE}[key]
    if pm:
        line(p, x, y-pm, x, y+pm, color, 2.2)
        for yy in (y-pm, y+pm):
            line(p, x-5.5, yy, x+5.5, yy, color, 2.2)
    attrs = dict(stroke='white', stroke_width=1.7, fill=color)
    if key == 1:
        el(p, 'rect', x=x-6.8, y=y-6.8, width=13.6, height=13.6, **attrs)
    elif key == 2:
        el(p, 'polygon', points=f'{x},{y-9} {x+8.7},{y+6.5} {x-8.7},{y+6.5}', **attrs)
    elif key == 3:
        el(p, 'polygon', points=f'{x},{y-10} {x+9},{y} {x},{y+10} {x-9},{y}', **attrs)
    else:
        el(p, 'circle', cx=x, cy=y, r=5.5, **attrs)


def panel(svg, rows, top, j, ratio):
    second = top > 500
    left = 114 + j*350
    right = left+310
    bottom = top+283
    p = el(svg, 'g')
    lo, hi = (.025, .425) if second else (.055, .645)
    ymin, ymax = (-105, -5) if second else (-70, -10)
    def px(x):
        return left + (right-left)*(x-lo)/(hi-lo)
    def py(h):
        return top + (bottom-top)*(ymax-h)/(ymax-ymin)
    label(p, (left+right)/2, top-19, 'r = '+ratio.replace('.', ','), 23, INK, 600, 'middle')
    for y in (range(-20, -101, -20) if second else range(-10, -71, -10)):
        line(p, left, py(y), right, py(y))
        if j == 0:
            label(p, left-12, py(y)+6.7, str(y).replace('-', '−'), 19, DIM, anchor='end')
    line(p, left, bottom, right, bottom, '#879eaf', 1.6)
    for i in range(1, 5 if second else 7):
        x = px(i/10)
        line(p, x, bottom, x, bottom+6, '#879eaf', 1.6)
        label(p, x, bottom+29, f'0,{i}', 19, DIM, anchor='middle')
    if j == 0:
        label(p, 0, 0, 'ΔH смешения, кДж/моль', 21, DIM, anchor='middle',
              transform=f'translate(30 {top+141.5}) rotate(-90)')
    for name, color, width, attrs in [('C2_exp', CAL, 4.6, {}),
                                       ('D_V2_RK', RK, 3.6, {'stroke_dasharray': '12 8'})]:
        points = ' '.join(f'{px(x):.3f},{py(float(r[name])):.3f}' for x, _, r in rows)
        el(p, 'polyline', points=points, stroke=color, stroke_width=width,
           stroke_linecap='round', stroke_linejoin='round', fill='none', **attrs)
    for x, i, r in rows:
        g = el(p, 'g', id='point-'+str(i))
        a, b = px(x), py(float(r['H_exp']))
        pm = (bottom-top)/(ymax-ymin)*float(r['reported_pm'])
        key = 1 if i in (738, 739) else 2 if i in (746, 753) else 3 if i == 760 else 0
        el(g, 'title').text = (f"№ {i}   x(Y) = {x:g}   ΔH = {r['H_exp']} ± {r['reported_pm']}   "
                               f"CALPHAD C₂ = {float(r['C2_exp']):.2f}   "
                               f"Deffrennes V2 RK = {float(r['D_V2_RK']):.2f} кДж/моль")
        symbol(g, a, b, key, pm)
        if key:
            label(g, a-14, b+6, f'№ {i}', 18, TWO if key == 1 else EDGE, 700, 'end',
                  stroke='white', stroke_width=4, paint_order='stroke')


def main():
    if not __debug__:
        raise RuntimeError('Do not disable input checks')
    groups = load()
    svg = ET.Element('svg', xmlns='http://www.w3.org/2000/svg', width=str(W), height=str(H),
                     viewBox=f'0 0 {W} {H}', **{'font-family': 'Arial, DejaVu Sans, sans-serif'})
    title = 'Энтальпия смешения на разрезах Y–Al–Ga и Y–Ga–Ge'
    el(svg, 'title').text = title
    el(svg, 'desc').text = ('Сопоставлены 59 интегральных энтальпий из двух таблиц 7 '
        'Kanibolotsky и соавторов и расчёты однородной жидкости на тех же составах. '
        'Квадраты выделяют № 738 и 739 в двухфазной области модели. Треугольники '
        'выделяют № 746 и 753 вблизи излома, ромб отмечает № 760 на границе.')
    el(svg, 'rect', width=W, height=H, fill='white')
    label(svg, 46, 55, title, 38, INK, 700)
    symbol(svg, 56, 99, pm=11)
    label(svg, 78, 106, 'Обработка калориметрии авторами (± по табл. 7)', 22)
    line(svg, 684, 99, 747, 99, CAL, 4.6)
    label(svg, 764, 106, 'CALPHAD C₂', 22)
    line(svg, 1004, 99, 1067, 99, RK, 3.6, stroke_dasharray='12 8')
    label(svg, 1083, 106, 'Deffrennes V2 RK', 22)
    for idx, (sys, code, doi, temp, ratios, counts) in enumerate(SYSTEMS):
        top = 232 + idx*461
        _, a, b = sys.split('-')
        el(svg, 'rect', x=44, y=top-98, width=1789, height=49, fill='#edf3f7')
        label(svg, 61, top-65, sys.replace('-', '–')+' · '+temp+' К', 26, INK, 700)
        label(svg, 404, top-65, f'r = x({a}) / [x({a}) + x({b})]', 23)
        label(svg, 1814, top-65, f'{code}   ·   табл. 7   ·   {sum(counts)} точек', 21, DIM, anchor='end')
        for j, q in enumerate(ratios):
            panel(svg, groups[sys, D(q)], top, j, q)
        label(svg, (114+424+(len(ratios)-1)*350)/2, top+348, 'Мольная доля иттрия x(Y)', 22, INK, anchor='middle')
    # Use the gap left by the missing fifth archived section of the second system.
    x = 1517
    label(svg, x, 677, 'Фазовое состояние', 23, INK, 700)
    for key, y, heading, lines in [
        (1, 718, '№ 738 и 739', ['По модели C₂ в равновесии', 'жидкость и GeY (B33).', '№ 739 также вблизи излома.']),
        (2, 858, '№ 746 и 753', ['Рядом с изломом при', 'x(Y) ≈ 0,36 по данным C52.']),
        (3, 966, '№ 760', ['На границе жидкой области.', 'Излом при x(Y) ≈ 0,345.'])]:
        symbol(svg, x+8, y-6, key)
        label(svg, x+27, y, heading, 21, TWO if key == 1 else EDGE, 700)
        for j, s in enumerate(lines):
            label(svg, x, y+30+26*j, s, 19, DIM)
    line(svg, 45, 1067, 1834, 1067, GRID)
    label(svg, 46, 1101, 'Линии соединяют расчёты для однородной жидкости при табличных составах. Масштабы осей различаются между рядами.', 20, DIM)
    label(svg, 46, 1136, 'D. S. Kanibolotsky и соавт.  C51 · doi.org/'+SYSTEMS[0][2]+'  C52 · doi.org/'+SYSTEMS[1][2], 18, DIM)
    output = BASE/'results/sections.svg'
    ET.ElementTree(svg).write(output, encoding='utf-8', xml_declaration=True)
    print(output, '59 points, 9 sections')


if __name__ == '__main__':
    main()
