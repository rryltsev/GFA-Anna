"""W16. Чтение архивов без перезаписи. Запуск из GFA_Benchmark: python -B round9/w16/phases/check.py"""
import csv
import hashlib
import re
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
R = HERE.parents[1]
R8 = R.parent / 'round8'
EPS = 1e-9
BRANCHES = ('h15', 'partial', 'structural')
MODES = ('core', 'binary', 'extended')
METHODS = ['H'] + [b+'_'+m for b in BRANCHES for m in MODES]
HEAD = ['Система', 'Составов', 'Пар', 'Допуск H15', 'C(H)', 'Hit@2(H)', 'C(H15)', 'Hit@2(H15)',
        'C(неполный список)', 'Hit@2(неполный список)', 'C(структуры)', 'Hit@2(структуры)',
        'Температура и смысл', 'Охват', 'Составов в окне', 'Источник фаз', 'DOI фаз', 'Ссылка',
        'Локатор', 'Результат ночных проверок', 'Файл сценариев', 'DOI или патент Dmax']
LOCATORS = {
    'AgL':'С. 2, результаты и анализ, с. 3, рис. 1b',
    'CaL':'С. 2, результаты и анализ, с. 3, рис. 1c',
    'MgL':'С. 2, результаты и анализ, с. 3, рис. 1d',
    'La1':'С. 126, § 6.2, литература на с. 187',
    'Ho1':'С. 122–130, рис. 1 и аннотация',
    'Co1':'С. 508, § 3, рис. 1 и табл. 1, ссылка 2 на с. 514',
    'Ce1':'С. 129–130, табл. 1, строка System, столбец Ce, ссылка 4 на с. 134',
    'Cu1':'С. 1285–1291, рис. 1, заглавие и аннотация',
    'Zn1':'Рис. 3 и § 3.2, с. 2 и 4 PDF',
}
LIQ = 'Переменная, проекция ликвидуса по ДСК и бинарным данным'
MG = 'Mg ≥ 65 ат.%, 12,25% площади треугольника. Изотерма не найдена'
DETAILS = {
    'Ag-Mg-Yb': (LIQ, MG, '8 вариантов, включая уточнение YbAg1,053Mg0,947. C и Hit@2 прежние.', 'w04/mg_summary.csv'),
    'Al-C-La': ('572 °C по обзору, первоисточник не прочитан', 'Угол Al, границы для La неизвестны',
                '504 варианта с карбидами и вакансиями. Все прогнозы внутри каждого варианта дают ничью. Сторона Al–La из данных с Sb не закрывает тройку.', 'w08/cases.csv'),
    'Al-Co-Ho': ('600 °C отжиг по аннотации, связь с рисунком требует проверки',
                 'Угол Ho. Среди подписанных точек минимум 63,16 ат.% Ho в Ho12Co7',
                 'При добавлении четырёх позиций, включая номинальную Ho6Co2Al, C = 86/108 и Hit@2 = 0. Диапазон Co/Al не установлен.', 'w05/ho_scores.csv'),
    'B-Co-W': ('1273 K, около 1000 °C', 'Весь треугольник по двум перерисовкам одной схемы Haschke и др. Оригинал не получен, границы жидкой области не уточнены',
               'W3CoB6 на рис. 1 и W3CoB3 в табл. 1. Все 24 варианта дали C = 38/82 и Hit@2 = 0. Нужна сверка с оригиналом.', 'w13/alternatives.csv'),
    'Ca-Mg-Pd': (LIQ, MG, '405 вариантов с уточнением Ca0,94Mg2,06Pd и границами CaPd2. C и Hit@2 прежние.', 'w07/cases.csv'),
    'Ce-Cu-Ga': ('500 °C по сводке, оригинал Шевченко и др. не прочитан',
                 'Указано до 33,3 ат.% Ce. Все изученные составы содержат 70 ат.% Ce',
                 'При исключении Ce3Ga2 C = 15/46 и Hit@2 = 0. Замена на Ce5Ga3 сохранила исходное ранжирование.', 'w13/crystal_pairs.csv'),
    'Cu-Mg-Yb': ('400 °C, изотермическое сечение', 'До 67 ат.% Cu, 89,11% площади. Медный угол не исследован в этой работе',
                 '48 вариантов на основе дополненных списков R8. Отождествление τ3 и τ6 со структурами остаётся гипотезой. C от 106/310 до 107/310, Hit@2 = 0.', 'w03/yb_summary.csv'),
    'Mg-Pd-Yb': (LIQ, MG, '6 вариантов с уточнениями Mg–Pd, включая Mg306Pd77. C и Hit@2 прежние.', 'w04/mg_summary.csv'),
    'Mg-Yb-Zn': ('Переменная, 390 °C относится к эвтектике. Оболочка при 590 K расчётная',
                 'Вертикальный разрез Mg–Zn17Yb3 до 15 ат.% Yb. В стержнях 50–70 ат.% Yb',
                 '168 структурных вариантов, 4 при 5 ГПа и 2 расчётных при 590 K проверены отдельно. Во всех C = 33/39 и Hit@2 = 1.', 'w06/variants.csv'),
}

def rows(name, sep=','):
    with (R / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=sep))

def index(name, key, sep=','):
    values = rows(name, sep)
    out = {x[key]: x for x in values}
    assert len(out) == len(values), name
    return out

def near(a, b, tol=1e-9):
    assert abs(float(str(a).replace(',', '.'))-float(b)) <= tol, (a,b,tol)

def fmt(x):
    return f'{float(x):.6f}'.replace('.', ',')

def ranks(d, s):
    # Строгие пары Dmax. На границе двух мест перечисляем равновероятные выборки.
    cnt = Counter()
    for i,j in combinations(range(len(d)), 2):
        if d[i] == d[j]:
            continue
        diff = s[i]-s[j]
        cnt['tied' if abs(diff) <= EPS else 'correct' if diff*(d[i]-d[j]) > 0 else 'wrong'] += 1
    cut = sorted(s, reverse=True)[1]
    fixed = [i for i,x in enumerate(s) if x > cut+EPS]
    ties = [i for i,x in enumerate(s) if abs(x-cut) <= EPS]
    hits = [max(d[i] for i in fixed+list(v)) == max(d) for v in combinations(ties, 2-len(fixed))]
    p = sum(cnt.values())
    return p, F(2*cnt['correct']+cnt['tied'], 2*p), F(sum(hits),len(hits)), cnt

def scores():
    obs = index(R8/'observations.csv', 'obs_id')
    p8 = index(R8/'predictions.csv', 'obs_id')
    p13 = index('w13/predictions.csv', 'obs_id')
    q14 = index('w14/Сверка_120.csv', 'obs_id', ';')
    assert len(obs)==120 and obs.keys()==p8.keys()==p13.keys()==q14.keys()
    assert len({x['originating_doi'] for x in obs.values()})==7
    assert {x['system'] for x in obs.values()} == DETAILS.keys()
    for k,o in obs.items():
        q = q14[k]
        assert o['geometry']=='rod'
        assert o['system']==q['Система'] and o['formula']==q['Состав, ат.%']
        assert o['originating_doi']==q['Источник']
        assert int(q['Полное H15'])==int(o['system']=='B-Co-W')
        for x in (q['Dmax, мм'],o['Dmm'],o['high'],p8[k]['low'],p13[k]['low']):
            near(x,o['low'])
        for p in (p8[k],p13[k]):
            assert all(p[u]==o[u] for u in ('system','formula','originating_doi'))
        for m in METHODS:
            if p8[k][m]:
                near(p8[k][m],p13[k][m],1e-8)
            else:
                assert not p13[k][m]
    out = {}
    for system in DETAILS:
        ids = [k for k,x in obs.items() if x['system']==system]
        d = [F(obs[k]['low']) for k in ids]
        for m in METHODS:
            vals = [p8[k][m] for k in ids]
            if not any(vals):
                continue
            assert all(vals)
            pairs,c,h,cnt = ranks(d,list(map(float,vals)))
            assert ranks(d,[float(p13[k][m]) for k in ids]) == (pairs,c,h,cnt)
            out[system,m]=(len(d),pairs,c,h,cnt)
    assert len(out)==39 and sum(x[1] for (s,m),x in out.items() if m=='H')==641
    for f in (R8/'series.csv','w13/series.csv','w14/rational.csv'):
        seen=set()
        for x in rows(f):
            key=x['system'],x['method']
            if key[1] not in METHODS:
                continue
            n,p,c,h,cnt=out[key]
            assert (int(x['n']),int(x['pairs']))==(n,p)
            if 'Hit2' in x:
                assert (F(x['C']),F(x['Hit2']))==(c,h)
                assert all(cnt[t]==int(x[t]) for t in ('correct','tied','wrong'))
            else:
                near(x['C'],c)
                near(x['hit2'],h)
            seen.add(key)
        assert seen==out.keys(), f
    return obs,out

def branches(out):
    counts = Counter()
    for x in rows('w13/phase_sites.csv'):
        assert min(float(x['x'+i]) for i in '123') >= -EPS
        near(sum(float(x['x'+i]) for i in '123'),1)
        counts[x['system'],x['branch']+'_'+x['mode']]+=1
    paired = rows('w13/paired_phases.csv')
    assert len(paired)==len(counts)==30
    for x in paired:
        s=x['system']
        m=x['branch']+'_'+x['mode']
        assert counts[s,m]==int(x['positions'])
        for a,b in [('H','H'),('H15',m),('direct',m)]:
            near(x[a+'_C'],out[s,b][2])
            near(x[a+'_hit2'],out[s,b][3])
    balances=rows('w13/phase_balance.csv')
    assert len(balances)==60
    for x in balances:
        for a in 'hzp':
            near(sum(float(x[a+i]) for i in '123'),1,1e-7)
        for i in '123':
            near(x['h'+i],.85*float(x['z'+i])+.15*float(x['p'+i]),1e-7)
    for x in rows('w14/phases/branches.csv'):
        key=x['system'],x['branch_r8']+'_core'
        assert counts[key]==int(x['core_points'])
        near(x['R8_C'],out[key][2])
    macro=index('w13/macro.csv','method')
    for m in METHODS:
        a=macro[m]
        group=[s for s in DETAILS if (s,m) in out]
        assert int(a['systems'])==len(group)
        for field,pos in [('n',0),('pairs',1)]:
            assert int(a[field])==sum(out[s,m][pos] for s in group)
        for field,pos in [('C',2),('hit2',3)]:
            near(a[field],mean(out[s,m][pos] for s in group))
            near(a['same_H_'+field],mean(out[s,'H'][pos] for s in group))
        if m=='H' or m.endswith('_core'):
            print(m, len(group), a['n'], a['pairs'], fmt(a['C']),fmt(a['hit2']))

def table():
    obs,out=scores()
    branches(out)
    c14=index('w14/phases/coverage.csv','system')
    e14=index('w14/phases/evidence.csv','key')
    t8=index(R8/'Системы.csv','Система',';')
    t14=index('w14/Системы_14.csv','Система',';')
    assert c14.keys()==t8.keys()==t14.keys()==DETAILS.keys()
    result=[]
    for s,(temp,scope,note,scenario) in DETAILS.items():
        x=c14[s]
        a=e14[x['evidence_id']]
        assert all(a[k]==x[k] for k in ('system','doi','source','locator'))
        n,p=out[s,'H'][:2]
        admit='да' if s=='B-Co-W' else 'нет'
        assert (int(x['n']),int(x['pairs']))==(n,p)
        assert int(x['admitted_h15'])==int(admit=='да') and t14[s]['Полное H15']==admit
        assert t14[s]['Статус сечения']==x['status']
        assert set(x['branch_r8'].split('|'))=={b for b in BRANCHES if (s,b+'_core') in out}
        if x['n_in_window']:
            i='x'+str(1+s.split('-').index(x['element'])) if x['element'] else 'x1'
            count=sum(float(x['window_min_x'])-EPS<=float(o[i])<=float(x['window_max_x'])+EPS for o in obs.values() if o['system']==s)
            assert count==int(x['n_in_window'])
        line=[s,str(n),str(p),admit]
        for m,k8,k14 in [('H','C H','C(H)'),('h15_core','C H15 сечения','C(H15)'),
                           ('partial_core','C H15 частичные','C(частичные)'),('structural_core','C H15 структуры','C(структуры)')]:
            if (s,m) in out:
                c,h=out[s,m][2:4]
                near(t8[s][k8],c)
                near(t14[s][k14],c,5.01e-6)
                line.extend([fmt(c),fmt(h)])
            else:
                assert not t8[s][k8] and not t14[s][k14]
                line.extend(['',''])
        source=t14[s]['Первоисточник']
        assert {source}=={o['originating_doi'] for o in obs.values() if o['system']==s}
        if source=='cn101736209b':
            source=source.upper()
        assert (R/scenario).is_file()
        cite=a['citation'].replace('et al.', 'и др.').replace('citing ', 'по ссылке на ')
        line.extend([temp,scope,x['n_in_window'],cite,x['doi'],x['source'],LOCATORS[a['key']],note,'../../'+scenario,source])
        assert len(line)==len(HEAD)
        result.append(dict(zip(HEAD,line)))
    return result

def scenarios():
    # Эти результаты служат оценкой чувствительности, без повторного выбора масок.
    def check(values, n, c, h, col='Hit2'):
        assert len(values)==n
        for x in values:
            near(x['C'],c)
            near(x[col],h)
    yb=rows('w03/yb_summary.csv')
    assert Counter(x['branch'] for x in yb)=={'partial':32,'structural':16}
    assert {round(float(x['C'])*310,8) for x in yb}=={106,107}
    assert all(float(x['Hit2'])==0 for x in yb)
    mg=rows('w04/mg_summary.csv')
    check([x for x in mg if x['system']=='Ag-Mg-Yb'],8,2/3,1)
    check([x for x in mg if x['system']=='Mg-Pd-Yb'],6,9/32,0)
    pairs=rows('w04/mg_pairs.csv')
    assert len(pairs)==73 and all(x['H']==x['H15']==x['shortcut'] for x in pairs)
    ho=index('w05/ho_scores.csv','case')
    check([ho['mask00']],1,127/216,0)
    check([ho['mask15']],1,86/108,0)
    assert all(int(x['changed_pairs'])==0 for x in rows('w14/ho_pairs.csv'))
    zn=rows('w06/variants.csv')
    assert Counter(x['scope'] for x in zn)=={'structural':168,'5GPa_control':4,'calculated_590K':2}
    check(zn,174,33/39,1)
    check(rows('w07/cases.csv'),405,16/29,0)
    la=rows('w08/cases.csv')
    check(la,504,.5,.9)
    assert all(int(x['ties'])==6 for x in la)
    ce=rows('w12/Ce_summary.csv')
    assert len(ce)==30 and all(float(x['C_H15'])==.5 and float(x['Hit2_H15'])==.6 for x in ce)
    modes={x['mode']:x for x in rows('w13/crystal_pairs.csv') if x['system']=='Ce-Cu-Ga'}
    check([modes['omit']],1,15/46,0,'hit2')
    check([modes['Ce3Ga2'],modes['Ce5Ga3']],2,.5,.6,'hit2')
    assert int(modes['omit']['changed_pairs'])==8 and int(modes['Ce5Ga3']['changed_pairs'])==0
    check(rows('w13/alternatives.csv'),24,38/82,0,'hit2')
    env=index('w13/envelope.csv','set')
    near(env['vertices']['Cmax'],40/82)
    near(env['only_boride']['Cmax'],39/82)
    near(env['only_boride']['hit_max'],0)

def evidence():
    verified=set()
    for f,n in [('w14/phases/evidence.csv',35),('w15/phases/evidence.csv',21),('w15/phases/samples.csv',11)]:
        items=rows(f)
        assert len(items)==n
        for x in items:
            asset=((R/f).parent/x['asset']).resolve()
            assert hashlib.sha256(asset.read_bytes()).hexdigest().lower()==x['sha256'].lower(), asset
            verified.add(asset)
    assert all(x['new_full_section']=='0' for x in rows('w15/phases/evidence.csv'))
    samples=rows('w15/phases/samples.csv')
    assert all(x['add_to_H15']=='0' for x in samples)
    assert {float(x['x']) for x in samples if x['new_vs_w05_w13']=='1'}=={.03,.15}
    queue=index('w15/finish/Очередь_09.csv','№',';')
    review=index('w15/phases/review.csv','no')
    assert review.keys()=={'104','105','21','61','51','52','62'}
    for k,x in review.items():
        q=queue[k]
        assert q['Ветка']=='H15' and q['DOI'].lower()==x['doi'].lower()
        assert x['priority']==q['Приоритет']
    print('SHA-256, уникальных путей',len(verified),'из 67 записей. Запросов проверено',len(review))

def main():
    if not __debug__:
        raise RuntimeError('Проверки требуют запуска без ключа -O')
    expected=table()
    scenarios()
    evidence()
    csv_path=HERE/'H15.csv'
    assert csv_path.read_bytes().startswith(b'\xef\xbb\xbf')
    actual=rows(csv_path,';')
    assert list(actual[0])==HEAD and actual==expected
    for link in re.findall(r'\]\(([^)]+)\)', (HERE/'notes.md').read_text('utf-8-sig')):
        if not link.startswith('https://'):
            assert (HERE/link.split('#')[0]).is_file(),link
    print('OK: 9 систем, 120 стержней, 641 пара, 39 сравнений, 60 балансов. Основной H15 только B-Co-W.')

if __name__=='__main__':
    main()
