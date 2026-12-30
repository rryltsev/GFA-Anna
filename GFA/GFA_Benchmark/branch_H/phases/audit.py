"""Review current phase registry without changing it. No input labels are read."""
from pathlib import Path
import csv,json,hashlib,collections,sys,re
D=Path(__file__).resolve().parent
B=D.parents[1]
def write(name,data):
 with (D/name).open('w',encoding='utf-8-sig',newline='') as o:
  w=csv.DictWriter(o,list(data[0]),lineterminator='\n')
  w.writeheader();w.writerows(data)
def records(f):
 return list(csv.DictReader(f.open(encoding='utf-8-sig'),delimiter='\t' if f.suffix=='.tsv' else ','))
def system(f):return '-'.join(sorted(re.findall('[A-Z][a-z]*',f)))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
al=records(D/'allowlist.csv')
phase=records(D/'phases.csv')
archive=records(B/'engine/data/phases.csv')
assert phase[:178]==archive
source_coverage=[
('Be-Cu-Zr','primary','Не найден полный проверенный перечень равновесных соединений Be–Cu, Be–Zr и тройных фаз.','phase6/6',''),
('B-Co-W','primary','Ряд боридов подтверждён, полного набора Co–W, W–B и тройных фаз в используемой версии нет.','phase4/1','10.1007/BF00902597'),
('B-Co-Nb','primary','В обзоре Argent, p. 338, Fig. 7, при 800 °C видны области A и B без однозначных формул. Для работы при 1100 °C доступен реферат. Объединение с боридной системой Mo не допускается.','phase6/1','https://hero.epa.gov/reference/4789716/'),
('Ag-P-Pt','primary','Не подтверждён полный набор фосфидов Pt–Ag–P. Патент на стекло не является фазовой оценкой.','phase6/4',''),
('Cu-P-Pt','primary','Данных о фосфидах и кристаллизации отдельных сплавов недостаточно для всех трёх сторон и тройных фаз.','phase6/5',''),
('Ni-P-Pt','primary','Сводные указатели Pt–Ni–P не дали проверяемого перечня кристаллических фаз во всей системе.','phase6/3',''),
('Ag-Ca-Mg','primary','На сечении 350 °C изучено 0–35 ат.% Ca. Найдены P1–P4, для P3 в доступном тексте нет состава.','phase3/7','10.1007/s11669-021-00926-5'),
('Ag-Mg-Yb','primary','Только угол Mg-богатых сплавов по DSC и бинарным данным.','phase1/12','10.1038/s41598-017-03643-7'),
('Ca-Mg-Pd','primary','Только угол Mg-богатых сплавов по DSC и бинарным данным.','phase1/14','10.1038/s41598-017-03643-7'),
('Mg-Pd-Yb','primary','Только угол Mg-богатых сплавов по DSC и бинарным данным.','phase1/13','10.1038/s41598-017-03643-7'),
('Cu-Mg-Yb','primary','Публикация D описывает топологию предполагаемого ликвидуса на основе DSC, бинарных данных и аналогии с Ca. Независимой полной проверки тройных соединений нет.','phase3/9','10.1016/j.actamat.2017.02.013'),
('Ce-Cu-Ga','primary','Изменение объёма при кристаллизации и свойства отдельных сплавов не задают все тройные фазы.','phase6/8','10.1016/j.intermet.2017.04.017'),
('La-Mg-Ni','primary','Часть фаз гидридной литературы относится к переменным составам. Проверенные статьи покрывают отдельные сечения Mg–Ni и Ni-богатый край.','phase1/11','https://www.sciencedirect.com/science/article/abs/pii/S092583881002815X'),
('Cu-Ga-Zr','primary','Найденный указатель относится к неравновесным аморфным сплавам. Полной фазовой оценки металлидов не найдено.','phase6/7','https://www.researchgate.net/publication/315571664_Cu-Ga-Zr'),
('Al-Co-Gd','thresholds','Локальная таблица Zhou et al. 2007, T1 и выводы, p. 135, охватывает лишь ≤33,3 ат.% Gd при 1173 K. Пороговая серия имеет 51–56 ат.% Gd.','phase1/20','10.1016/j.jallcom.2006.04.061'),
('C-Fe-P','thresholds','Проверенные указатели не дают полной самостоятельной сводки фосфидов и карбидов.','phase1/23',''),
('Nb-Ni-Ta','thresholds','Не проверен полный перечень переменных тройных растворов.','phase1/24',''),
('Ni-Sn-Ta','thresholds','Не найдена отдельная проверяемая сводка равновесных фаз.','phase6/2',''),
('Ni-P-Pd','thresholds','Данные об аморфизации и кристаллизации отдельных образцов не задают полную диаграмму.','phase1/21',''),
('Cu-P-Pd','thresholds','Проверяемого полного списка фосфидов не получено.','phase1/22','')]
reject=[dict(system=s,origin=o,reason=reason,search_jsonl_and_1based_line=line,source_id=src) for s,o,reason,line,src in source_coverage]
write('not_admitted.csv',reject)
examined={r['system'] for r in al}|{r['system'] for r in reject}
for filename in ['primary.tsv','thresholds.tsv']:
 for f in (B/'expansion').glob('*/'+filename):
  for r in records(f):
   assert system(r['formula']) in examined, (f,r['formula'])
un=[]
def part(parent,key,fs,source,locator,issue):
 for f in fs.split():un.append(dict(parent=parent,system=system(f),formula=f,source=source,locator=locator,status=key,caution=issue))
part('Al-Co-Gd','incomplete_section','Gd2Co17 GdCo5 Gd2Co7 GdCo3 GdCo2 GdCo0.74Al1.26 GdAl2 GdAl3 CoAl Co2Al5 Co4Al13 Co2Al9','10.1016/j.jallcom.2006.04.061','Table 1, p. 133','Only Gd ≤ 33.3 at.%')
part('B-Co-Nb','incomplete_section','CoB Co2B Co3B NbCo3 NbCo2 NbCo NbB2 Nb3B4 NbB Nb3B2 Nb2Co21B6 NbCoB','B. B. Argent, Phase diagrams of alloys based on niobium','p. 338 Fig. 7','A and B unresolved, phase labels nominal at 800 °C')
part('Ag-Ca-Mg','partial_liquidus','Mg54Ag17 Mg37Ag9 Mg5Ag17 MgAg Mg2Ca','10.1038/s41598-017-03643-7','Fig. 1a','Mg-rich region only')
part('Ag-Mg-Yb','partial_liquidus','Mg54Ag17 Mg37Ag9 Mg5Ag17 MgAg Mg2Yb','10.1038/s41598-017-03643-7','Fig. 1b','Mg-rich region only')
part('Ca-Mg-Pd','partial_liquidus','Mg6Pd Mg5Pd2 MgPd Mg2Ca','10.1038/s41598-017-03643-7','Fig. 1c','selected visible labels only')
part('Mg-Pd-Yb','partial_liquidus','Mg6Pd Mg5Pd2 MgPd Mg2Yb','10.1038/s41598-017-03643-7','Fig. 1d','selected visible labels only')
part('Cu-Mg-Yb','partial_liquidus','Mg2Yb CuYb Cu2Yb Cu7Yb2 Mg2Cu Cu2Mg','10.1016/j.actamat.2017.02.013','pp. 190, 192–193','illustrative binary phases considered by authors')
part('Al-Ce-Cu','conflict_with_archive','Cu5Al4 Cu3Al','10.1007/s11669-010-9677-9','p. 275','additional binary nominal points absent from fixed Al-Cu inventory')
write('partial_phases.csv',un)
sources=[]
for src,url in sorted(set((r['source'],r['url']) for r in phase)):
 subset=[i for i,t in enumerate(phase) if (src,url)==(t['source'],t['url'])]
 origin='archive_metadata' if min(subset)<178 else 'new_source'
 key='inherited_as_recorded' if min(subset)<178 else 'diagram_or_phase_assessment'
 for match,value in [('Rontó','SEM_EDAX_local_region'),('T. Wada','annealed_ribbon_XRD'),('Villars','structural_handbook'),('Jia & Xu','eutectic_products'),('Raghavan','phase_diagram_bulletin'),('Уткин','structural_review'),('Huang & Lee, 2011','reported_individual_phase')]:
  if src.startswith(match):key=value
 sources.append(dict(origin=origin,kind=key,source=src,url=url,systems='|'.join(sorted(set(phase[i]['system'] for i in subset))),n_core=sum(phase[i]['level']=='core' for i in subset),n_extra=sum(phase[i]['level']=='extra' for i in subset)))
write('sources.csv',sources)
ref=[json.loads(s) for s in (D/'download.jsonl').read_text(encoding='utf8').splitlines() if json.loads(s)['status']=='ok']+[json.loads((D/'local.json').read_text(encoding='utf8'))]
byfile={Path(x['path']).name:x for x in ref}
asset=[]
for file,loc in [('GdCoAl.pdf','pp 2,4 T1 and conclusion'),('NbNiZr.pdf','p4 section 5.1–5.2'),('CuTiZr.pdf','pp1–3 F1,2 and conclusions'),('Utkina.pdf','pp43,51,54,68,69 T1.3,1.6,1.7,1.10 F1.8'),('CoMo.pdf','p1 §2.1'),('NbCoB.pdf','p14 F7')]+[(x+'.jpg',x) for x in ['ag1','ag6','ca2','ca9','ca13','ca16','co12','co14','co16']]:
 r=byfile[file]
 assert r['sha256']==sha(D/file),file
 asset.append(dict(file=file,sha256=r['sha256'],url=r['url'],pages_or_figures=loc,method='builtin_vlm',license='local study only'))
asset.append(dict(file='not_downloaded',sha256='',url='https://doi.org/10.1007/s11669-010-9677-9',pages_or_figures='pp 275,277 Table 1',method='indexed text and HTML table, phase5 line 2',license='bibliographic reference'))
write('assets.csv',asset)
fixed=['phases.csv','allowlist.csv','compositions.csv','sources.csv','partial_phases.csv','not_admitted.csv','assets.csv','assemble.py','audit.py']
(D/'sha256.json').write_text(json.dumps({f:sha(D/f) for f in fixed},indent=2)+'\n',encoding='utf8')
print('checked',len(archive),len(phase),len(al),len(reject))

