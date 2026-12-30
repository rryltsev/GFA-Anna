"""Registry of historical and reviewed phase coordinates. No experimental target or model input."""
import csv, json, re, hashlib, pathlib, itertools, collections, math
D=pathlib.Path(__file__).resolve().parent
B=D.parents[1]
def read(path):
 with path.open('r',encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def write(name,data):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
def sy(elements):return '-'.join(sorted(elements))
def sf(f):return sy(re.findall('[A-Z][a-z]?',f))
def coords(f):
 xs={e:float(n or 1) for e,n in re.findall('([A-Z][a-z]?)([.0-9]*)',f)}
 assert len(xs)==len(sf(f).split('-')) and all(x>0 for x in xs.values()),f
 return json.dumps({k:100*v/sum(xs.values()) for k,v in sorted(xs.items())})
p=B/'engine/data/phases.csv'
archive=read(p)
systems=[sy(x.split('-')) for x in json.loads((B/'engine/data/inputs.json').read_text(encoding='utf-8-sig'))['systems']]
assert len(archive)==178 and sum(r['level']=='core' for r in archive)==146 and len(systems)==9
rows=archive[:]
def add(ff,source,doi,note,level='core'):
 for f in ff.split():
  rows.append(dict(system=sf(f),formula=f,source=source,url='https://doi.org/'+doi,note=note,level=level))
ca='10.1016/j.calphad.2021.102325'
nb='10.2320/matertrans.MB200713'
ag='10.1016/j.calphad.2022.102487'
ti='10.2320/matertrans.MJ200742'
add('Mg2Ca Mg2Cu MgCu2 Cu5Ca CuCa CuCa2','J. Wang et al. 2021, Figs. 2, 9, 13, 16',ca,'Бинарные соединения по полному расчётному ликвидусу и диаграммам, с экспериментальными точками в области Mg–Cu. Включена CuCa2 из оценки Ca–Cu.')
add('Mg19Cu40Ca41','J. Wang et al. 2021, Abstract + Fig. 2',ca,'P1, 300 °C. Состав первой напечатанной границы. Не номинальная стехиометрия.')
add('Mg16.71Cu75Ca8.29','J. Wang et al. 2021, Abstract + Fig. 2',ca,'Mg(25−x)Cu75Ca(x), начальная граница x=8.29, 300 °C. Не номинальная стехиометрия.')
add('Mg21Cu42Ca37','J. Wang et al. 2021, Abstract + Fig. 2',ca,'P1, 300 °C. Противоположная граница одной и той же фазы.','extra')
add('Mg9.29Cu75Ca15.71','J. Wang et al. 2021, Abstract + Fig. 2',ca,'Mg(25−x)Cu75Ca(x), 300 °C. Противоположная граница x=15.71 той же фазы.','extra')
add('NbNi3 Nb6Ni7','T. Tokunaga et al. 2007, p. 2266 §§5.1.1–5.2',nb,'Бинарные интерметаллиды Nb–Ni. Принимается опубликованная оценка, в которой Nb–Zr содержит растворы, тройные соединения не заданы. Восемь Ni–Zr совпадают с исходной таблицей.')
add('AgZr AgZr2','Jin et al. 2022, Fig. 1c',ag,'Бинарная диаграмма Ag–Zr. В Ag–Cu нет линейных интерметаллидов по рис. 1a. Сторона Cu–Zr как в исходном наборе.')
add('Cu4AgZr','Jin et al. 2022, Abstract + Figs. 2, 6',ag,'Номинальная формула. Установлены широкие области гомогенности при 500 и 600 °C.')
add('Cu2TiZr','W.-R. Chiang et al. 2007, pp. 1631–1633, Figs. 1–2',ti,'Номинальная формула единственной тройной фазы при 800 °C по 36 отожжённым образцам. Пределы Ti20–30 Zr20–30 Cu42–54. Соединений Ti–Zr нет на сечении. Cu–Ti и Cu–Zr взяты из общей таблицы по разным температурам.')
al='10.1007/s11669-010-9677-9'
mo='10.1016/j.calphad.2021.102354'
add('Ce3Al Ce2Al CeAl CeAl2 CeAl3 Ce3Al11','V. Raghavan 2010, p. 275, Binary Systems',al,'Сторона Al–Ce по сводке фаз. Полиморфы объединены. Высокотемпературная β-Ce3Al11 обозначается также CeAl4.')
add('Cu6Ce Cu5Ce Cu4Ce Cu2Ce CuCe','V. Raghavan 2010, p. 275, Binary Systems',al,'Пять фаз по сводке Ce–Cu. Переменную растворимость алюминия в Cu5Ce и Cu4Ce не дискретизируем.')
add('Al61.5Cu30.8Ce7.7 Al55.3Cu34.2Ce10.5 Al45.6Cu47.3Ce7.1 Al65.2Cu14.8Ce20','V. Raghavan 2010, p. 275, Table 1, τ1–τ4',al,'Первые опубликованные крайние составы в ат.%. Для τ2 приоритет столбца ат.% перед неувязкой индекса Ce с прототипом Th2Zn17. τ3 не включена в оценку Bo выше 400 °C.')
add('AlCuCe','V. Raghavan 2010, p. 275, Table 1, τ5',al,'Пятая фаза фиксированного состава в отожжённых образцах.')
add('Al57.5Cu34.8Ce7.7 Al49.7Cu39.7Ce10.5 Al43.4Cu49.4Ce7.1 Al58Cu22Ce20','V. Raghavan 2010, p. 275, Table 1, τ1–τ4',al,'Вторые границы диапазонов ат.%, а не самостоятельные фазы. Сумма τ2 и τ3 равна 99.9 вследствие округления.','extra')
add('AlCu2Ce2','V. Raghavan 2010, p. 275 Table 1 + p. 277',al,'τ′ наблюдается в литых сплавах, отдельно от пяти равновесных фаз.','extra')
nurl='https://www.ctcms.nist.gov/~davydov/99Davy_Co-Mo_JPE_20_5.pdf'
uurl='https://www.materials.kiev.ua/abstract/80/Diser_Utkina.pdf'
def refadd(ff,name,url,note,level='core'):
 for f in ff.split():rows.append(dict(system=sf(f),formula=f,source=name,url=url,note=note,level=level))
refadd('Co2Mo3 Co7Mo6 Co3Mo','Davydov & Kattner 1999, JPE 20, p. 5 §2.1',nurl,'σ, μ, ε. Номинальные формулы по термодинамической оценке Co–Mo. σ представлена как Co2Mo3 согласно авторам и доле около 40% Co, а не инверсией индексов из табл. 1.3 Уткина.')
refadd('Co9Mo2','Davydov & Kattner 1999, JPE 20, p. 5 §2.1',nurl,'θ как самостоятельная фаза спорна. Авторы предпочитают трактовку как парамагнитный ГПУ-раствор.','extra')
add('Co3B Co2B CoB','Liu et al. 2021, Figs. 12, 14, 16',mo,'Сводка стабильных боридов Co. Проверено по Уткину, с. 54, табл. 1.7.')
add('Mo2B MoB MoB2 Mo2B5 MoB4','Liu et al. 2021, Figs. 12, 14, 16',mo,'Бориды на разных температурных сечениях и ликвидусе. Для бористой крайней фазы MoB4 взято обозначение карты, состав вблизи 79–80 ат.% B.')
add('Mo2CoB2 MoCoB MoCo2B4','Liu et al. 2021, Figs. 12, 14, 16',mo,'Тройные фазы равновесной оценки при 1073 и 1373 K. Сопоставлены с таблицей 1.10 Уткина.')
refadd('Mo2Co21B6','С. В. Уткин 2021, с. 68–69, рис. 1.8, табл. 1.10, строка 2',uurl,'τ2 в структурной сводке, соответствует τ в области богатой кобальтом на рис. 12 и 14 Liu et al. 2021.')
refadd('MoB12 Co23B6 Mo3CoB3 Mo3CoB4 Mo3CoB6','С. В. Уткин 2021, табл. 1.6, 1.7, 1.10',uurl,'Вне принятой совокупности сечений Liu. Структура или устойчивость части соединений неопределённа, Co23B6 метастабилен.','extra')
items=[
 ('Al-Ce-Cu','reviewed_range',al,'Пять тройных фаз. Первая сторона диапазона в core, вторая и τ′ из литого образца в extended. Общая сторона Al–Cu сохранена по архиву с 5 формулами, есть отличия от перечня Raghavan.'),
 ('B-Co-Mo','reviewed_nominal',mo,'Полные сечения 1073 и 1373 K и ликвидус CALPHAD. Для τ и переменных составов приняты структурные номиналы. Конкурирующие диаграммы дают другой перечень тройных боридов.'),
 ('Ag-Cu-Zr','reviewed_nominal',ag,'Ag–Cu без линейных фаз. Общий Cu–Zr включает ZrCu5, альтернативное Zr2Cu9 только в расширенном наборе.'),
 ('Cu-Ti-Zr','reviewed_nominal',ti,'Ti–Zr без линейных фаз. Cu(Ti,Zr)2 представлен бинарными концами. На рис. 2 отдельные границы предложены авторами приближённо.'),
 ('Nb-Ni-Zr','reviewed_binary_only',nb,'CALPHAD 2007, полные сечения 773/1073 K. Нет независимого свидетельства об отсутствии всех иных соединений. Нет соединений Nb–Zr.'),
 ('Ca-Cu-Mg','reviewed_range',ca,'Полная оценка CALPHAD. Для двух фаз с указанным диапазоном при 300 °C первый опубликованный конец в core, оба в extended. Прямой эксперимент в области Mg–Cu.'),
]
for r in rows:
 assert sf(r['formula'])==sy(r['system'].split('-'))
 coords(r['formula'])
assert all(not set(r['system'].split('-'))<=set(s.split('-')) for r in rows[len(archive):] for s in systems)
def inventory(s,scope,doi='',caution=''):
 sub=[r for r in rows if set(r['system'].split('-'))<=set(s.split('-'))]
 core=[r for r in sub if r['level']=='core']
 keys=[coords(r['formula']) for r in core]
 assert len(keys)==len(set(keys)),s
 return dict(system=s,scope=scope,binary_core=sum(r['system'].count('-')==1 for r in core),ternary_core=sum(r['system'].count('-')==2 for r in core),extra=len(sub)-len(core),n_core_including_elements=len(core)+3,reference=doi,caution=caution)
allow=[inventory(s,'legacy', 'engine/data/phases.csv','Исторический список для воспроизведения. Не гарантирует полноты по всем температурам или всем публикациям.') for s in systems]+[inventory(*x) for x in items]
write('phases.csv',rows)
write('allowlist.csv',allow)
write('compositions.csv',[dict(**r,at_percent=coords(r['formula']),origin='legacy' if i<len(archive) else 'extension') for i,r in enumerate(rows)])
(D/'legacy.sha256').write_text(hashlib.sha256(p.read_bytes()).hexdigest()+'  engine/data/phases.csv\n',encoding='ascii')
print([(r['system'],r['binary_core'],r['ternary_core'],r['extra']) for r in allow])
