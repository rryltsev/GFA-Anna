"""Локальное приложение для трёх вспомогательных наборов. Читает только исходные PDF."""
from evidence import *
assert len(data)==149
data.clear()
for form in ('Mg70Yb30','Mg65Yb35'):
    add(21,yb,form,'YbMg2','binary_end','400 °C','PDF 3 §4.1, начало','Ширина 30–35 ат.% Yb в ссылке [4], согласуется с тройными опытами. Бинарные пределы не соединять с пределами замещения Cu без дополнительных данных.')
add(21,yb,'YbCu0.003Mg1.997','YbMg2','structure','ДТА, охлаждение 5 K/мин','PDF 4 §4.2.1','EPMA до 0,1 ат.% Cu, при уточнении принята практически нулевая растворимость.')
for f in ['MgYb2Zn2','MgYbZn2','MgYbZn3','YbZn']:
    add(55,zn,f,f,'off_hull','590 K','PDF 12 рис. 11a','Открытый символ в расчёте, не вывод о равновесии в реальном опыте.')
extra=list(data)
data.clear()

b='B-Co-Mo'
n='La-Mg-Ni'
many(18,b,'Mo2CoB2 MoCoB MoCo2B4 Mo2Co21B6','model_nominal','1073 K','PDF 7 §2.2, 8 табл. 4, 11 рис. 12','Стехиометрии из описания. Таблица 4 использует округлённые доли, для τ 0,07/0,72/0,21 в порядке Mo/Co/B.')
many(18,b,'Mo3CoB3','metastable','нет T равновесия','PDF 7 §2.2 и 8 табл. 4','Присутствует в модели, метастабильная фаза по тексту.')
many(18,b,'CoB Co2B MoB4 Mo2B5 MoB Mo2B Co3Mo Co7Mo6','model_nominal','1073 K','PDF 8 табл. 4 и 11 рис. 12','Формула µ-фазы дана как структурный номинал, не граница раствора.')
tab18="""
A1 a CoB 0.06 49.60 50.34
A1 b Co2B 0.25 65.40 34.35
A1 c Mo2CoB2 39.40 20.04 40.56
A2 d Mo2CoB2 39.70 20.41 39.89
A2 e Co2B 0.22 66.4 33.38
A3 f Co2B 0.21 66.1 33.69
A3 g τ 7.06 72.73 20.21
A3 h MoCoB 34.25 33.07 32.68
A4 i MoCoB 33.66 32.98 33.36
A4 j τ 7.70 72.26 20.04
A5 l MoCoB 32.91 33.09 34.00
A5 m Co 0.58 99.02 0.40
A6 n MoCoB 33.18 33.79 33.03
A6 o Co 1.05 98.67 0.28
A6 p Co3Mo 25.11 74.65 0.24
A7 q MoCoB 34.26 33.51 32.23
A7 r Co3Mo 24.72 75.12 0.16
A7 s Co7Mo6 42.90 56.51 0.59
A8 t MoCoB 32.70 33.25 34.05
A8 u Co3Mo 25.19 74.27 0.54
A8 v Co7Mo6 43.75 55.89 0.36
"""
for row in tab18.strip().splitlines():
    sample,letter,ph,mo,co,B=row.split()
    assert abs(float(mo)+float(co)+float(B)-100)<1e-6
    add(18,b,f'Mo{mo}Co{co}B{B}',ph,'anneal_EPMA','1073 K 30 суток',f'PDF 2 табл. 2, {sample} {letter}′','WDS. Только Co-богатый угол. После j′ в источнике сразу l′.')

many(19,n,'LaMg LaMg2 LaMg3 La2Mg17 LaMg12 La3Ni La7Ni3 LaNi La2Ni3 La7Ni16 LaNi3 La2Ni7 LaNi5 Mg2Ni MgNi2','model_inventory','разные T','PDF 3 табл. 1','Список для модели, не означает совместную стабильность при одной T.')
many(19,n,'LaMg2Ni La2MgNi2 La2Mg0.5Ni0.5 La2Mg0.34Ni0.66','model_nominal','расчёт 773/763/673 K','PDF 3–4 §3.3 и табл. 1,2','Фиксированные τ1, τ2, τ4, τ5. Остальные τ3, τ6, τ7 с растворимостью.')
for ph,f in [('τ1','LaNiMg2'),('τ2','La2Ni2Mg'),('τ3','La0.4Mg0.6Ni2'),('τ4','La2Ni0.5Mg0.5'),('τ5','La2Ni0.66Mg0.34'),('τ7','La0.985Ni0.015Mg2')]:
    add(20,n,f,ph,'section_end' if ph=='τ3' else 'section_nominal','500 °C, 3 недели','PDF 7 рис. 2 и 8 табл. 3','У τ3 0<x≤0,60, край x=0 не включён. У τ7 x≈0,015. Область τ6 только гипотеза.')
with fitz.open(path_of(20)) as pdf:
    for p in (5,6):
        chunks=re.split(r'(?m)^\((\d+[AB]?)\) (Annealed|As-cast)',pdf[p-1].get_text().replace('\x04','τ'))
        for code,typ,body in zip(chunks[1::3],chunks[2::3],chunks[3::3]):
            parts=re.split(r'(?m)^((?:La|Ni|Mg|τ)[a-zA-Z0-9]*|\(La\))\n',body)
            for phase,block in zip(parts[1::2],parts[2::2]):
                vals=re.findall(r'(?m)^\d+\.\d$',block)
                if not vals:
                    assert code=='31' or (code=='6' and phase=='NiMg2')
                    continue
                assert len(vals)==2
                A,N=map(float,vals)
                M=100-A-N
                assert M>=0
                form=''.join(e+format(x,'g') for e,x in [('La',A),('Ni',N),('Mg',M)] if x)
                add(20,n,form,phase,'anneal_EPMA' if typ=='Annealed' else 'cast_EPMA',
                    '500 °C 3 недели' if typ=='Annealed' else 'литой',
                    f'PDF {p} табл. 2 №{code}','Измерены La и Ni, Mg вычислен по разности. '+('Обозначение Ni2Mg в источнике не согласуется с Ni 34 ат.%.' if code=='4' and phase=='Ni2Mg' else ''))
many(23,n,'La43Ni17Mg5','refined','850 °C 15 мин, охлаждение до 350 °C 0,1 °C/мин','PDF 2 табл. 1, 3 табл. 2','Монокристалл, за пределы реально определённой структуры не экстраполировать.')
for f,ph in [('La67.5Ni25.8Mg6.7','La43Ni17Mg5'),('La51.1Ni48.9','LaNi'),('La43.6Ni36.9Mg19.5','La2Ni2Mg')]:
    add(23,n,f,ph,'EDS','850→350 °C, затем до комнатной T','PDF 3 §3.1','EDXS основной и двух вторичных фаз, не равновесные границы.')
history=list(data)
if __name__=='__main__':
    print(Counter((r['id'],r['group']) for r in history))
    output('history.csv',history)
    output('additional.csv',extra)
