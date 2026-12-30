"""Append source-checked coordinates to the immutable historical registry. No target input."""
from pathlib import Path
import hashlib, csv, json, re, itertools, collections
D=Path(__file__).resolve().parent
B=D.parents[1]
old=B/'branch_H/phases'
def load(p):
 with p.open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,rows):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def atoms(f):
 toks=re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)',f)
 assert ''.join(a+b for a,b in toks)==f and len(toks) in [2,3],f
 vals={k:float(n or 1) for k,n in toks}
 assert len(vals)==len(toks) and min(vals.values())>0,f
 return {k:100*v/sum(vals.values()) for k,v in sorted(vals.items())}
def sy(f):return '-'.join(atoms(f))
seed=json.loads((old/'sha256.json').read_text(encoding='utf-8'))
for name in ['allowlist.csv','phases.csv','sources.csv','compositions.csv','not_admitted.csv']:
 assert sha(old/name)==seed[name]
phases=load(old/'phases.csv')
allow=load(old/'allowlist.csv')
legacy=phases[:]
assert len(phases)==236 and len(allow)==15 and legacy[:178]==load(B/'engine/data/phases.csv')
old_subsets=[set(r['system'].split('-')) for r in allow]
descs={}
def add(formulas,src,url,note,level='core',kind='phase_diagram'):
 url=('https://doi.org/'+url if url.startswith('10.') else url)
 for f in formulas.split():
  assert not any(set(atoms(f))<=x for x in old_subsets),f
  phases.append(dict(system=sy(f),formula=f,source=src,url=url,note=note,level=level))
 descs[(src,url)]=kind
def admit(s,scope,doi,caution):
 assert sorted(s.split('-'))==s.split('-')
 subset=[t for t in phases if set(atoms(t['formula']))<=set(s.split('-'))]
 core=[t for t in subset if t['level']=='core']
 n=sum(t['system'].count('-')==1 for t in core)
 assert {sy(t['formula']) for t in core}=={s}|{'-'.join(pair) for pair in itertools.combinations(s.split('-'),2)},s
 assert len(set(str(atoms(t['formula'])) for t in subset))==len(subset),s
 allow.append(dict(system=s,scope=scope,binary_core=n,ternary_core=len(core)-n,extra=len(subset)-len(core),n_core_including_elements=len(core)+3,reference=doi,caution=caution))
NB='10.1007/s11669-013-0275-5'
W='10.2497/jjspm.45.507'
add('NbB2 Nb2B3 Nb3B4 Nb5B6 NbB Nb3B2','Wind et al. 2014, Table 1 p. 44',NB,'Все шесть составов из сводки Nb–B, включая Nb2B3 без указанной температуры существования.')
add('Nb2Co7 NbCo2 Nb6Co7','Wind et al. 2014, Table 1 pp. 44–45',NB,'Одинаковая формула трёх политипов NbCo2 представлена одной точкой. Nb2Co7 сохраняется по бинарной таблице при T <1086 °C.')
add('NbCoB2 Nb3Co4B7 NbCoB NbCo2B NbCo2B3','Wind et al. 2014, Table 1 p. 46, Table 3 p. 50, discussion pp. 57–58',NB,'τ1, τ2, τ3, τ4 и τ6. Полиморфы NbCoB свёрнуты. Nb3Co5B2 не подтвердился при проверке авторами. Введён подтверждённый NbCo2B.')
add('NbCo22B6','Wind et al. 2014, pp. 57–58, τ5',NB,'Первый край области гомогенности Nb(2−x)Co(21+x)B6 при 1100 °C по EPMA при постоянной доле бора.')
add('Nb2.1Co20.9B6','Wind et al. 2014, pp. 57–58, τ5',NB,'Второй край того же диапазона.','extra')
admit('B-Co-Nb','reviewed_range',NB,'Внутренняя область при 1100 °C, бинарные соединения по табл. 1. Бинарная сторона B–Co общая с B–Co–Mo. Для τ5 взят первый край области гомогенности.')
add('W2B5 WB W2B','K. Takagi 1998, p. 508, Fig. 1',W,'Полный край W–B как подписан при 1273 K. Для W2B5 используется название на сечении, опубликованные данные о точной стехиометрии расходятся.')
add('WCo3 W6Co7','K. Takagi 1998, p. 508, Fig. 1',W,'Co–W при 1273 K. Номинальные формулы областей гомогенности.')
add('W3CoB6 W2CoB2 WCoB W2Co21B6','K. Takagi 1998, p. 508, Fig. 1',W,'Четыре подписанные тройные фазы при 1273 K. Сверены с K. Bartsch 1994 p. 204 Fig. 1. Пунктирная граница жидкости не добавляется как фаза.')
add('WB2 WB4','Neutron diffraction and observation of superconductivity for tungsten borides, WB and W2B4, 2012, introduction','https://www.sciencedirect.com/science/article/pii/S1293255812001999','Другие сообщения о богатых бором соединениях. WB2 может соответствовать ревизии номинального W2B5. WB4 — спорное наименование богатой бором фазы. Это только проверка чувствительности.','extra')
admit('B-Co-W','reviewed_nominal',W,'Двойное чтение сечения 1273 K. Вторая публикация воспроизводит ту же диаграмму и не является отдельным экспериментом. Общая сторона B–Co по исходному списку.')
LA='10.1016/j.jallcom.2009.10.155'
t9='https://teses.usp.br/teses/disponiveis/85/85134/tde-16092015-102833/publico/2015CasiniInfluencia.pdf#page=50'
add('LaMg LaMg2 LaMg3 La2Mg17 LaMg12','L. G. Zhang et al. 2010, Fig. 1',LA,'La–Mg в принятой оценке. LaMg2 имеет узкий температурный интервал устойчивости.')
add('La3Ni La7Ni3 LaNi La2Ni3 La7Ni16 LaNi3 La2Ni7 LaNi5','L. G. Zhang et al. 2010, Fig. 2',LA,'La–Ni в принятой оценке. Низко- и высокотемпературная La2Ni7 дают одну точку.')
add('Mg2Ni MgNi2','L. G. Zhang et al. 2010, Fig. 3',LA,'Mg–Ni в принятой оценке.')
add('LaMg2Ni La2MgNi2','La–Ni–Mg, 500 °C, experimental section; Zhang et al. 2010, Figs. 11–13','10.1016/j.jallcom.2005.01.025','τ1 и τ2. Прямое подтверждение состава методом EPMA и XRD, также Casini 2015, табл. 9.')
add('La0.4Mg0.6Ni2','La–Ni–Mg, 500 °C, experimental section','10.1016/j.jallcom.2005.01.025','τ3, единственный включённый конечный состав (La1−xMgx)Ni2 при 0 < x ≤ 0.60. Открытый конец x=0 не включался.')
add('La2Mg0.5Ni0.5 La2Mg0.34Ni0.66','Casini 2015, Table 9, τ4, τ5',t9,'Соответствие точкам на рис. 11–13 Zhang. Номинальная формула пересказана по таблице. Структурные аналоги La4NiMg и La23Ni7Mg4.')
add('La43Ni17Mg5','Inorg. Chem. 2009, 48, 11586–11593, Table 2','10.1021/ic901422v','τ6. Экспериментальный состав с установленной структурой попадает внутрь трёх независимо напечатанных интервалов Casini T9, соответствует третьей точке La-богатой части на F11–13 Zhang. Принадлежность записи к τ6 следует из координат.')
add('La0.9845Mg2Ni0.0155','Casini 2015, Table 9, τ7',t9,'τ7, La(1−x)Mg2Nix, x=0,0155 по таблице. Область у LaMg2 на рис. 11 и 12 Zhang плохо разрешена. Небольшая добавка Ni по 10.1016/j.jallcom.2005.01.025. Уточнять чувствительность.')
admit('La-Mg-Ni','reviewed_range',LA,'Полная оценка 2010, рис. 1–3, 11–13. Семь тройных фаз. Координаты по экспериментальному сечению и сводным таблицам. Для τ6 и τ7 желательно проверить устойчивость без этих точек.')

FE='10.1016/j.calphad.2025.102866'
add('Y2Fe17 Y6Fe23 YFe3 YFe2','Y–Fe–B, CALPHAD 2025, Fig. 16a–c',FE,'Сторона Y–Fe. Все четыре номинала также представлены в бинарной оценке 10.1007/s11669-017-0574-3.')
add('FeB Fe2B','Y–Fe–B, CALPHAD 2025, Fig. 16a–c',FE,'Два равновесных борида Fe на трёх сечениях. Метастабильный Fe3B не включался.')
add('YB66 YB12 YB6 YB4 YB2','Y–Fe–B, CALPHAD 2025, Fig. 16a–c',FE,'Сторона Y–B. Все пять номиналов видны также на рис. 7, 10 статьи S0966979524004072.')
add('Y2Fe14B YFe4B4 YFe2B2 Y5Fe2B6 YFeB4 Y3FeB7','Y–Fe–B, CALPHAD 2025, Fig. 16a–c, τ1–τ6',FE,'Нумерация и номинальные составы по подписям на трёх сечениях 673, 873 и 1073 K. Второй источник S0966979524004072 не подтверждает все шесть фаз в эксперименте, сравнивать τ5 и τ6 следует по формулам из-за перестановки номеров.')
admit('B-Fe-Y','reviewed_nominal',FE,'Три сечения 673, 873 и 1073 K в расчётной оценке. Расхождение по наличию шестой фазы с экспериментом при 600 и 800 °C (S0966979524004072, иная нумерация).')

# ADDITIONS
assert phases[:236]==legacy
for reg in allow:
 s=reg['system']
 ref=set(s.split('-'))
 for level in ['core','extended','binary']:
  selected=[r for r in phases if set(atoms(r['formula']))<=ref and (level=='extended' or r['level']=='core') and (level!='binary' or r['system'].count('-')==1)]
  n=int(reg['binary_core'])+(0 if level=='binary' else int(reg['ternary_core']))+(int(reg['extra']) if level=='extended' else 0)
  assert len(selected)==n and len({str(atoms(t['formula'])) for t in selected})==n,(s,level,n)
srcs=load(old/'sources.csv')
for (source,url),kind in descs.items():
 sub=[r for r in phases if r['source']==source and r['url']==url]
 srcs.append(dict(origin='round3',kind=kind,source=source,url=url,systems='|'.join(sorted({t['system'] for t in sub})),n_core=sum(t['level']=='core' for t in sub),n_extra=sum(t['level']=='extra' for t in sub)))
comp=load(old/'compositions.csv')+[dict(**r,at_percent=json.dumps(atoms(r['formula'])),origin='round3') for r in phases[236:]]
write('phases.csv',phases);write('compositions.csv',comp);write('allowlist.csv',allow);write('sources.csv',srcs)
print('Verified',len(legacy),'prior +',len(phases)-len(legacy),'new coordinates. Added',[(t['system'],t['binary_core'],t['ternary_core']) for t in allow[15:]])

