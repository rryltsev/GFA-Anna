"""Физические страницы PDF отсчитываются от 1. Номиналы и измерения разделены."""
from pathlib import Path
import csv
import hashlib
import re
from collections import Counter
from math import fsum
import pymupdf as fitz

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
IDS=(18,19,20,21,22,23,24,29,51,52,53,54,55,61,62,63,64,68,74,75,76,77,78,109,110,111,112)
def read(path,sep=';'):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter=sep))
def output(name,rows):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter=';')
        w.writeheader()
        w.writerows(rows)
def path_of(i):
    return ROOT/'papers-new-2'/f'{i}.pdf'
queue={int(x['№']):x for x in read(ROOT/'literature_request/Очередь_09.csv')}
sites=[x for x in read(ROOT/'round9/w13/phase_sites.csv',',') if x['mode']=='core']
FORM=re.compile(r'([A-Z][a-z]?)(\d*\.?\d*)')
def parse(system,formula):
    pieces=FORM.findall(formula)
    assert ''.join(a+b for a,b in pieces)==formula
    vals={a:float(b or 1) for a,b in pieces}
    assert len(pieces)==len(vals) and vals.keys()<=set(system.split('-')),(formula,system)
    total=fsum(vals.values())
    q=[vals.get(a,0)/total for a in system.split('-')]
    assert len(q)==3 and abs(fsum(q)-1)<1e-12
    return q
data=[]
def add(i,system,formula,phase,group,T,locator,note=''):
    q=parse(system,formula)
    dup=[]
    for s in sites:
        if s['system']==system and max(abs(q[k]-float(s['x'+str(k+1)])) for k in range(3))<1e-8:
            dup.append(s['branch']+'/'+s['phase'])
    data.append(dict(id=i,system=system,formula=formula,x1=f'{q[0]:.12f}',x2=f'{q[1]:.12f}',x3=f'{q[2]:.12f}',phase=phase,
                     group=group,T=T,locator=locator,note=note,duplicate_W13='|'.join(dup),doi=queue[i]['DOI']))
def many(i,sys,forms,g,T,loc,note=''):
    for f in forms.split():
        add(i,sys,f,f,g,T,loc,note)

yb='Cu-Mg-Yb'
ho='Al-Co-Ho'
la='Al-C-La'
zn='Mg-Yb-Zn'
ca='Ca-Mg-Pd'
ag='Ag-Mg-Yb'
pd='Mg-Pd-Yb'

# Изотерма до 67 ат.% Cu. Фазы из табл. 1 и ответы по табл. 2.
for tag,fs,note in [
    ('τ1','YbCu9Mg2','Cu 75 ат.%, за пределами окна. Ссылка [6].'),
    ('τ2','Yb0.55Mg0.45Cu2 Yb0.37Mg0.63Cu2','(Yb1−xMgx)Cu2, 0,45≤x≤0,63. Химическая ширина вдоль Cu и данные EPMA отдельно.'),
    ('τ3','Yb2Cu2Mg','Исходное предположение. Уточнено в №51.'),
    ('τ4','Yb4CuMg Yb4Cu0.75Mg1.25','Yb4Cu1−xMg1+x, 0≤x≤0,25. Столбец комментариев x≈1 табл. 1 противоречит формуле и тексту.'),
    ('τ5','Yb23Cu7Mg4','Практически стехиометрическая.'),
    ('τ6','Yb2Cu0.2Mg0.8','Исходное предположение. Уточнено в №51.'),
    ('YbCu','YbCu YbCu0.98Mg0.02','Mg на местах Cu.'),
    ('YbMg2','YbMg2 YbCu0.12Mg1.88','Yb(CuxMg1−x)2. x≤0,06 по табл. 1, край 4 ат.% Cu. В тексте около 2 ат.% Cu.'),
    ('Cu2Mg','Cu2Mg Cu2Yb0.24Mg0.76','Cu2(YbxMg1−x), около 8 ат.% Yb.'),
]:
    for f in fs.split():
        g='literature' if tag=='τ1' else ('section_end' if ' ' in fs else 'section_nominal')
        add(21,yb,f,tag,g,'400 °C' if tag!='τ1' else 'вне окна','PDF 2 табл. 1, 4 рис. 1 и §4.1',note)
many(21,yb,'CuMg2 YbCu2','section_nominal','400 °C','PDF 2,4 табл. 1 и рис. 1')
many(21,yb,'YbCu3.5 YbCu4.5 YbCu6.5','literature','не привязана к 400 °C','PDF 2 табл. 1 [5]','Грань Cu–Yb вне исследованного окна.')
# Колонка EPMA Yb, Cu, Mg. Номера 4, 8, 12 не относятся к отожжённым при 400 °C.
raw21 = {
1:'YbMg2 31.0 0.4 68.6|CuMg2 0.6 32.2 67.2|Mg 0.3 0.1 99.6',
2:'YbMg2 33.1 1.4 65.5|CuMg2 0.8 31.8 67.4|τ2 16.3 64.5 19.2',
3:'Cu2Mg 7.9 65.5 26.6|τ2 15.2 64.3 20.5|CuMg2 1.1 31.8 67.1|YbMg2 33.2 2.6 64.2',
4:'τ2 17.4 67.3 15.3|YbMg2 34.3 2.0 63.7',
5:'τ2 17.6 65.5 16.9|YbMg2 34.6 2.0 63.4|τ3 43.2 36.4 20.4|Eutectic 39.5 26.9 33.6',
6:'τ2 17.9 67.3 14.8|YbCu2 34.5 65.5 0.0|YbCu 49.5 50.1 0.4',
7:'τ2 17.8 65.7 16.5|YbCu 51.2 48.6 0.2|τ3 42.0 39.2 18.8',
8:'YbCu 51.4 48.2 0.4|τ3 42.5 38.4 19.1|Eutectic 40.0 28.6 31.4',
9:'YbMg2 33.9 3.7 62.4|τ3 42.7 37.2 20.1|YbCu 52.1 47.9 0.0',
10:'τ5 68.6 19.4 12.0|YbMg2 35.8 2.0 62.2|YbCu 52.1 46.8 1.1',
11:'τ5 70.3 19.0 10.7|YbCu 52.3 47.4 0.3|Yb 100.0 0 0',
12:'τ5 69.2 18.2 12.6|YbMg2 36.7 0.6 62.7',
13:'τ4 68.7 15.0 16.3|Yb 94.4 1.8 3.8',
14:'τ6 66.8 6.7 26.5|τ4 68.5 11.5 20.0|Yb 100.0 0 0',
15:'τ6 66.2 6.6 27.2|YbMg2 36.6 0.1 63.3|Yb 98.6 0.1 1.3',
}
for sample,txt in raw21.items():
    for part in txt.split('|'):
        ph,a,b,c=part.split()
        assert abs(sum(map(float,(a,b,c)))-100)<.011
        group={4:'cast_EPMA',8:'DTA_EPMA',12:'DTA_EPMA'}.get(sample,'anneal_EPMA')
        temp={4:'литой',8:'после ДТА',12:'после ДТА'}.get(sample,'400 °C, 2–4 недели')
        form=''.join(e+x for e,x in [('Yb',a),('Cu',b),('Mg',c)] if float(x)>0)
        add(21,yb,form,ph,'aggregate' if ph=='Eutectic' else group,temp,
            'PDF 3 табл. 2 №'+str(sample),'Смесь, исключить.' if ph=='Eutectic' else 'EPMA (Yb,Cu,Mg). Анализ участка, не состав шихты. №13 τ5 без измерения.')
for f,ph,g,t,loc,note in [
 ('Yb2Cu1.83Mg','τ3','refined','380 °C 36 ч после ДТА','PDF 1–3 табл. 1, 2 и рис. 1','Ритвельд, SOF Cu 0,915(6). Замена Yb2Cu2Mg.'),
 ('Yb9.034CuMg3.966','τ6','refined','350 °C 7 ч, проверка 400 °C 4 недели','PDF 1, 2, 4 табл. 1, 3 и рис. 3','Монокристалл, SOF Yb3 0,034(3). Замена Yb2Cu0.2Mg0.8.'),
 ('Yb42.5Cu38.4Mg19.1','τ3','EPMA','см. №21 №8','PDF 2 табл. 1','Повтор №21 табл. 2 №8. В тексте 42,5/38,0/19,5.'),
 ('Yb42.5Cu38.0Mg19.5','τ3','EPMA_alt','общий состав по тексту','PDF 1,2 §1 и §3.1','Вариант EPMA из текста.'),
 ('Yb66.2Cu6.6Mg27.2','τ6','EPMA','см. №21 №15','PDF 2 табл. 1','Повтор №21 табл. 2 №15.'),
 ('Yb2Cu1.7Mg','τ3','open_limit','400 °C','PDF 3 §3.1 и 9 §4','Предельная координата при x→0,3 в 0,1<x<0,3.'),
 ('Yb2Cu1.9Mg','τ3','open_limit','400 °C','PDF 3 §3.1 и 9 §4','Предельная координата при x→0,1 в 0,1<x<0,3.'),
 ('Yb128Cu108Mg64','τ3','projected_end','400 °C','PDF 3 §3.1 и 9 §4','Альтернатива 36 ат.% Cu при Yb/Mg=2. Расчёт из доли, не отдельное измерение.'),
 ('Yb122Cu117Mg61','τ3','projected_end','400 °C','PDF 3 §3.1 и 9 §4','Альтернатива 39 ат.% Cu при Yb/Mg=2. Расчёт из доли, не отдельное измерение.'),
]:
    add(51,yb,f,ph,g,t,loc,note)

for f in ('Ho10CoAl3','Ho14Co3Al3','Ho6Co2Al','Ho6Co2.5Al0.5'):
    add(61,ho,f,'Ho6Co2+xAl1−x' if f.startswith('Ho6') else f,
        'section_end' if f.startswith('Ho6') else 'section_nominal','600 °C, 1 месяц','PDF 14 подпись и 20 рис. 1, PDF 16,18 табл. 1,3',
        'Край одной области 0≤x≤0,5.' if f.startswith('Ho6') else 'Точка в частичном сечении Ho–Ho2Al–Ho12Co7.')
many(61,ho,'Ho2Al Ho3Co Ho12Co7','section_nominal','600 °C, 1 месяц','PDF 5,20 рис. 1')
many(61,ho,'Ho3Co3Al','structure','600 °C, 1 месяц','PDF 5,16 табл. 1','За границей рис. 1.')
many(62,ho,'Ho6Co2Al','structure','873 K, 2 недели','PDF 2–4 §2, табл. 1, 2','Номинал Ho, для монокристалла Y, не Ho, уточнён x=0,02(1).')
many(63,ho,'Ho14Co3Al3','structure','873 K, 2 недели','PDF 2,3 табл. 1','Номинал Ho. EDX других образцов, монокристалл Y.')
many(64,ho,'Ho2CoAl3','sample','800 °C 10 суток','PDF 4,11 рис. 1d','Шихта, обнаружена примесь HoAl3 около 36,5°. Не доказана граница гомогенности.')
for f,p in [('Al15.65Co48.39Ho35.96','HoCoAl'),('Al18.24Co41.31Ho40.45','Ho2Co2Al'),('Al13.58Co53.49Ho32.94','HoCo2')]:
    add(54,ho,f,p,'cast_EDS','дуговая плавка, XRD при комнатной T','PDF 6,9 табл. I,II','Литой Ho36Co48Al16 с 2,5 мас.% оксида Ho. Состав фазы, не равновесная граница.')
for i in (109,110):
    many(i,ho,'AlHo2 Al2Ho3 AlHo Al2Ho Al3Ho','adjacent_edge','773 K','PDF 2 рис. 1 и табл. 1','Общая грань с системой '+('Ti' if i==109 else 'Zr'))
many(109,ho,'Al17Ho2','contested','773 K, 4 суток','PDF 2 табл. 1 и рис. 1','Учтено в полях 10–13 системы Al–Ti–Ho.')
many(110,ho,'Al17Ho2','absent','773 K, более недели','PDF 3 §3.2.1 и 4 рис. 6','Отсутствует. Доли Ho и Al поменяны местами в подписи против текста. XRD Al + Al3Ho.')
many(111,ho,'Ho2Al17','structure','литой, отжиг не описан','PDF 2,4 табл. 2','R-3m, РФА. Стехиометрия из кратностей 6:51. Свободных заселённостей в табл. 2 нет.')
for i,loc in [(22,'PDF 2,4 рис. 10 и табл. 2'),(112,'PDF 2,3 рис. 1–4 и табл. 1')]:
    many(i,la,'La3Al La2Al Al4La5 AlLa Al2La Al3La Al11La3','adjacent_edge','773 K, '+('>240 ч' if i==22 else '30 суток'),loc,'Только общая бинарная сторона. '+('Zr' if i==22 else 'Sb, до 50 ат.%'))
add(112,la,'Al34.53La65.47','La2Al','sample','773 K, 30 суток','PDF 2,3 §3.2','Состав пробы, признанной однофазной. Осторожно: текст отсылает к рис. 2 для 34:66, для рис. 3 дано 40:60.')
many(75,la,'La3AlC','structure','общий режим 900 °C 21 сутки','PDF 2–4 табл. I, II и Discussion','a=510,9(1) пм. Заселённость углерода уточняли только для Sc.')
many(76,la,'La3AlC','structure','литой','PDF 5 табл. II и правый столбец','a=5,12 Å. Нет анализа вакансий C.')
many(77,la,'La2C3','structure','1400 K, 4 недели','PDF 2 и 7 §2.1, §3','Стехиометрический край. В аннотации обобщённо указано 1150 K.')
many(77,la,'La2C2.7','structure','1100 K, 4 недели','PDF 2 и 7 §2.1, §3','Дефицитный край. Между ними двухфазная область. Данные табл. 2 с H не переносить.')
add(77,la,'La2C2.67','La2C2.7','nominal_alt','1100 K','PDF 2 §2.1','Запись x=0,33 в тексте для того же края, точность не установлена.')
many(78,la,'La3Al','binary_nominal','около 400–520 °C','PDF 2,3 табл. 1, рис. 1a','hP8. После отжига при 400 °C распад на La и LaAl. Не переносить на 572 °C.')

for sys,f in [(ca,'Ca4PdMg'),(ag,'Yb4AgMg'),(pd,'Yb4PdMg')]:
    many(29,sys,f,'structure','900 K ±30 K, 2 ч','PDF 2,3 табл. 1–3','Yb4PdMg монокристалл, 16e для Pd и Mg. 94,8% относится к Ag в Ca4AgMg, не переносить.')
for sys,f in [(ca,'CaMgPd'),(ag,'YbMgAg'),(pd,'YbMgPd')]:
    many(53,sys,f,'structure','1023 K','PDF 1–2 §2 и табл. 2,3','TiNiSi, 4c, 1–2% второй фазы, область гомогенности не определена.')
many(68,pd,'YbPdMg','structure','около 900 K 2 ч','PDF 2–4 табл. 1–3','Pnma, 4c. Смесь Mg/Pd относится к Nd.')
many(74,ca,'Ca3Pd Ca5Pd2 Ca3Pd2 CaPd CaPd2','binary_nominal','разные T','PDF 3–5 рис. 1, табл. 1','Ca3Pd требует 1 месяца при 500 °C.')
many(74,ca,'Ca9Pd','tentative','разные T','PDF 3,5 §3.2.1','Приблизительно. Структура не установлена.')
for f in ('CaPd1.86','CaPd3.17'):
    add(74,ca,f,'CaPd2','hot_end','закалка с высокой T, не указана','PDF 3–4 §3.1, рис. 1,2','Край по РФА закалённых сплавов. Пределы не относятся к одной подтверждённой T.')
for i,f in enumerate(('Mg74.9Yb18Zn7.1','Mg74.7Yb18Zn7.3','Mg74.3Yb19.1Zn6.6','Mg76.8Yb16.9Zn6.4','Mg75.2Yb18Zn6.9')):
    add(24,zn,f,'giant','EDS_mean' if i==4 else 'EDS','723 K 10 мин, закалка','PDF 2 рис. 2 '+('Average' if i==4 else str(i+1)),
        'Данные выделений. Авторская средняя сумма 100,1. Не границы гомогенности.')
add(24,zn,'Mg14ZnYb3','giant','model','723 K 10 мин, закалка','PDF 4 табл. 1 и §3.3','Модель базовой структуры P6/mmm. Вакантность или смешение Zn7 не определены.')
for f,ph,g in [('Zn79Mg6Yb15','Zn17Yb3-type','quench_EPMA'),('Zn67Mg23Yb10','Z','quench_EPMA'),('Zn74Mg12Yb14','QC','metastable')]:
    add(52,zn,f,ph,g,'649 °C, закалка','PDF 2 §2, 4 рис. 3b, 5 текст под рис. 4','WDS фаз в Zn72.5Mg15Yb12.5. После 580 °C 66 ч квазикристалл исчезает, остаются аппроксимант и Z.')
many(55,zn,'MgYbZn4 MgYbZn5 MgZn2 YbZn2 Mg2Yb','calculated_590','590 K','PDF 12 рис. 11a, 13 рис. 12','Только твёрдые фазы. EDX не определяет долю Mg в предполагаемом MgYbZn5.')
