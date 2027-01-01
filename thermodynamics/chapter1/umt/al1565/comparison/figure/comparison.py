"""Signed residuals vs calorimetry for the nine pilot cells, Al-Ni-Zr at 1565 K.

Run with python -B comparison.py. Only the standard library and ../models9.csv
are required. Residuals and summary scores are recalculated before rounding.
"""
import csv
import math
from html import escape
from pathlib import Path
from statistics import fmean
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
ROWS = ('AN-5.04', 'AN-5.11', 'AN-5.22', 'AN-2.04', 'AN-3.05', 'AN-2.32',
        'AN-3.32', 'AN-1.05', 'AN-4.05')
MODELS = (
    ('GRACE', 'GRACE', '#752791', 'circle'),
    ('Deffrennes_V2_RK', 'Deffrennes V2 RK', '#a9480c', 'diamond'),
    ('CALPHAD_A', 'CALPHAD A', '#007567', 'square'),
    ('Miedema_V2', 'Миедема V2', '#225daf', 'triangle'),
)
INK, DIM, RULE = '#152d42', '#415b71', '#d5dfe6'
XZERO, UNIT, TOP, DY = 1122, 25, 250, 84
BOTTOM = TOP + len(ROWS) * DY


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read_data(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == len(ROWS) and {r['id'] for r in rows} == set(ROWS),
            'Expected all nine unique pilot IDs')
    for r in rows:
        code = r['id']
        require(int(r['run']) == int(code[3]), f'Wrong experimental run for {code}')
        if 'T_K' in r:
            require(float(r['T_K']) == 1565, f'Wrong temperature for {code}')
        counts = [int(r['N_' + e]) for e in ('Al', 'Ni', 'Zr')]
        require(sum(counts) == 800 and min(counts) > 0, f'Wrong cell for {code}')
        for field in ['experiment', 'SEM'] + [key for key, *_ in MODELS]:
            r[field] = float(r[field])
            require(math.isfinite(r[field]), f'Nonfinite {field} for {code}')
        require(r['SEM'] > 0, f'Invalid SEM for {code}')
        require(all(abs(r[m] - r['experiment']) < 16.2 for m, *_ in MODELS),
                f'Rescale the residual axis before plotting {code}')
    return sorted(rows, key=lambda r: ROWS.index(r['id']))


def number(value, digits=2, sign=False):
    prefix = '+' if sign and value > 0 else ''
    return prefix + f'{value:.{digits}f}'.replace('-', '−').replace('.', ',')


def graphic(rows):
    title = 'Энтальпия смешения жидких сплавов Al–Ni–Zr при 1565 К'
    desc = ('Девять выбранных составов, по три независимых старта МД. Слева показаны '
            'числа атомов в ячейке, калориметрия и GRACE со стандартной ошибкой. '
            'Справа для каждой модели от нуля отложена разность расчёта и опыта. '
            'Отрицательная разность означает более экзотермический прогноз.')
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1632" height="1180" '
        'viewBox="0 0 1632 1180" role="img" aria-labelledby="title desc" '
        'font-family="Arial, sans-serif">',
        f'<title id="title">{title}</title><desc id="desc">{desc}</desc>',
        '<rect width="1632" height="1180" fill="white"/>',
    ]
    add = svg.append

    def text(x, y, msg, size=19, color=INK, weight=400, anchor='start'):
        add(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
            f'font-size="{size}" font-weight="{weight}" fill="{color}">{escape(msg)}</text>')

    def line(x1, y1, x2, y2, color=RULE, width=1, opacity=1.):
        add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{color}" stroke-width="{width}" opacity="{opacity}"/>')

    def mark(x, y, color, shape, size):
        if shape == 'circle':
            add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{size}" fill="{color}"/>')
        else:
            offsets = {
                'diamond': [(0,-1.2), (1.2,0), (0,1.2), (-1.2,0)],
                'square': [(-.87,-.87), (.87,-.87), (.87,.87), (-.87,.87)],
                'triangle': [(0,-1.23), (1.14,.86), (-1.14,.86)],
            }[shape]
            points = ' '.join(f'{x + i*size:.2f},{y + j*size:.2f}' for i, j in offsets)
            add(f'<polygon points="{points}" fill="{color}"/>')

    text(40, 51, title, 35, weight=700)
    text(40, 88, 'Девять пилотных точек из пяти опытов   •   Три старта МД на состав   •   Все энергии в кДж/моль атомов', 21, DIM)
    line(40, 109, 1592, 109)
    text(40, 149, 'MAE по 9 точкам', 21, weight=700)
    for x, (m, name, color, shape) in zip([290, 559, 914, 1277], MODELS):
        mae = fmean(abs(r[m] - r['experiment']) for r in rows)
        mark(x, 141, color, shape, 8)
        text(x + 19, 149, name, 21, weight=700)
        text(x + {'GRACE': 121, 'Deffrennes_V2_RK': 225, 'CALPHAD_A': 176,
                  'Miedema_V2': 175}[m], 150, number(mae, 3), 24, color, 700)
    line(40, 174, 1592, 174)

    # The same row holds composition, measurement, MD and all four forecasts.
    text(40, 229, 'Точка', 19, weight=700)
    text(236, 204, 'Атомы', 18, DIM, 400, 'middle')
    atom_cols = [190, 250, 310]
    for xx, el in zip(atom_cols, ('Al', 'Ni', 'Zr')):
        text(xx, 229, el, 19, INK, 700, 'end')
    text(395, 229, 'Опыт', 19, INK, 700, 'end')
    text(518, 229, 'GRACE ± SEM', 19, MODELS[0][2], 700, 'middle')
    text(XZERO, 204, 'Отклонение от калориметрии  ΔH(расчёт) − ΔH(опыт)', 20, INK, 700, 'middle')
    for i in range(9):
        if i % 2 == 0:
            add(f'<rect x="32" y="{TOP + i*DY}" width="1568" height="{DY}" fill="#f5f8fa"/>')
    for k in range(-16, 17, 4):
        xx = XZERO + k * UNIT
        text(xx, 235, number(k, 0, True), 17, INK if not k else DIM, 700 if not k else 400, 'middle')
        line(xx, TOP, xx, BOTTOM, RULE if k else '#53697b', 1 if k else 2)
    line(627, TOP, 627, BOTTOM, '#bdcbd6')
    for i in (0, 3, 5, 7, 9):
        line(32, TOP + i*DY, 1600, TOP + i*DY, '#b6c7d4', 1.4)

    for i, r in enumerate(rows):
        y = TOP + (i + .5) * DY
        code = r['id']
        add(f'<g id="{code}"><title>{code}</title>')
        text(40, y+7, code, 20, weight=700)
        if r['flags'].strip():
            text(124, y+3, '†', 19, '#77410d', 700)
        for xx, el in zip(atom_cols, ('Al', 'Ni', 'Zr')):
            text(xx, y+7, r['N_'+el], 19, DIM, 400, 'end')
        text(395, y+7, number(r['experiment'], 1), 21, INK, 700, 'end')
        value = number(r['GRACE'], 3) + ' ± ' + number(r['SEM'], 3)
        text(518, y+7, value, 20, MODELS[0][2], 700, 'middle')
        for j, (m, name, color, shape) in enumerate(MODELS):
            err = r[m] - r['experiment']
            xx, yy = XZERO + UNIT * err, y + (j - 1.5)*18.5
            add(f'<g><title>{name}   ΔH = {number(r[m], 3)}   '
                f'ΔH(расчёт) − ΔH(опыт) = {number(err, 3, True)}</title>')
            line(XZERO, yy, xx, yy, color, 2.5, .46)
            mark(xx, yy, color, shape, 5.6)
            text(xx + (11 if err >= 0 else -11), yy+5.5, number(err, 2, True),
                 16, color, 700, 'start' if err >= 0 else 'end')
            add('</g>')
        add('</g>')

    # The paired differences use experimental run 2 minus run 3 for both pairs.
    text(40, 1045, 'Близкие составы в опытах 2 и 3', 21, INK, 700)
    for xx, i in [(40, 3), (809, 5)]:
        a, b = rows[i], rows[i+1]
        e, g = (a[k] - b[k] for k in ('experiment', 'GRACE'))
        text(xx, 1080, f"{a['id']} − {b['id']}     Опыт {number(e, 1, True)}     GRACE {number(g, 3, True)}", 21)
    line(40, 1100, 1592, 1100)
    text(40, 1131, 'Опыт дан для номинального состава. Модели рассчитаны для долей атомов в ячейке из 800 атомов. SEM отражает статистическую ошибку МД.', 18, DIM)
    text(40, 1161, 'MAE — среднее абсолютное отклонение по целевой выборке из девяти точек.', 18, DIM)
    text(809, 1161, '† В одном из трёх стартов отмечен сдвиг энтальпии или плотности.', 18, '#77410d')
    add('</svg>')
    result = '\n'.join(svg) + '\n'
    ElementTree.fromstring(result)
    return result


if __name__ == '__main__':
    data = read_data(ROOT.parent / 'models9.csv')
    (ROOT / 'AlNiZr_9.svg').write_text(graphic(data), encoding='utf8', newline='\n')
