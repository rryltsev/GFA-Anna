"""Audit the literature search offline. Does not update any previous registry."""
from pathlib import Path
import csv, hashlib, json

D=Path(__file__).resolve().parent
B=D.parents[1]
P=B/'round5/phases'
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def lines(p):
    return [json.loads(s) for s in p.read_text(encoding='utf-8-sig').split('\n') if s.strip()]
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def save(p,rows):
    with (D/p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
for name in ('phases.csv','allowlist.csv'):
    assert sha(P/name)==j(P/'sha256.json')[name]
for name in ('structural.csv','structural_allowlist.csv'):
    assert sha(D/name)==j(D/'sha256.json')[name]
prior=set(r['system'] for r in read(P/'allowlist.csv'))
struct=set(r['system'] for r in read(D/'structural_allowlist.csv'))
partial=set(r['system'] for r in read(B/'round4/phases/partial_allowlist.csv'))
kept=j(B/'round5/design.json')['kept']
miss=sorted(set(kept)-prior)
assert len(kept)==14 and len(miss)==10
evidence=[]
def entry(system,kind,locator,url,limitation,search):
    if url.startswith('10.'):url='https://doi.org/'+url
    for key in search.split():assert (D/(key+'.jsonl')).is_file(),key
    evidence.append(dict(system=system,round5_kept=int(system in kept),full_section_verified=0,structural_allowlisted=int(system in struct),partial_allowlisted=int(system in partial),kind=kind,locator=locator,url=url,limitation=limitation,query_files=search))
entry('Ce-Cu-Ga','reference','Михалічко и Гладишевський, с. 10, №21, ce_cite.pdf, PDF 8','https://publications.lnu.edu.ua/bulletins/index.php/chemisrty/article/download/6684/6685','Группа Шевченко, 500 °C, 1987, вып. 28, с. 7–16. Подтверждена библиография, исходный рисунок прочитать не удалось.','ceua6 ce_exact kiev_journal authors')
entry('Ce-Cu-Ga','reference','cugay.json, №29','10.37827/ntsh.chem.2022.70.069','Указано то же сечение. Более поздняя статья рассматривает также In.','rarebooks ru_maps archives2')
entry('Ce-Cu-Ga','one phase by citation','Михалічко и др. 2020, с. 46–47, 51, №6, ce2020.pdf, PDF 1, 2, 6','https://udhtu.edu.ua/public/userfiles/file/VHHT/2020/5/Mykhalichko.pdf','Для одной фазы типа BaCd11 указаны предельные CeCu6.56Ga4.44 и CeCu7.28Ga3.72, а также структурная точка CeCu7.1Ga3.9, со ссылкой на работу 1987 года. Полного сечения нет.','ce_exact')
entry('Ce-Cu-Ga','catalogue','serials.pdf, PDF 99, А21108','https://www.nationallibrary.bg/wp/wp-content/uploads/2016/06/uc_cyr.pdf#page=99','ISSN 0372-607X. Для 1987 г. отмечен фонд НБ, цифровых рисунков нет.','serials6')
entry('Ce-Cu-Ga','thesis','0413U005335, рис. 1а и табл. 1','https://nrat.ukrintei.ua/searchdoc/0413U005335/','На полном сечении La вместо Ce. Отдельные кристаллографические данные Ce не исчерпывают тройку.','rarebooks')
entry('Ce-Cu-Ga','structures','crys5.csv, COD, 6 строк, 4 формулы','https://crystallography.net/cod/result.php?el1=Ce&el2=Cu&el3=Ga&strictmin=3&strictmax=3&format=csv','CeCu4Ga, CeCu3Ga2, Ce2CuGa12, CeCuGa3. Без полного сечения.','cod_manual')
entry('B-Co-Er','structures','Vol. 6, ch. 49, pp. 368–369, Table 10. rare_boron.pdf, PDF 372–373','10.1016/S0168-1273(84)06006-2','Перечислены семь боридов. Разные температуры обработки, нет полного треугольника.','boride6 mg_cu_corner')
entry('B-Co-Er','other chemistry','Kuzma et al., abstract','10.1016/0022-5088(83)90071-1','В аннотации приведены изотермы Nd–Ni–B и Gd–Ni–B. Наличие отдельных кобальтовых боридов не доказывает полное сечение Er–Co–B.','boride6 zh_phases')
entry('Al-Co-Ho','other chemistry','Morozkin et al. 2018, 870/1070 K','10.1016/j.jssc.2018.02.009','Представитель ряда РЗМ–Co–Al именно Gd. Перенос сечения на Ho недопустим.','ru_maps zh_phases archives2')
entry('Al-Co-Ho','single specimen','Ho36Co48Al16','10.1109/intmag.2018.8508395','Отдельный сплав не определяет фазовые равновесия всех составов.','zh_phases')
entry('Cu-Mg-Yb','partial section','Yb–Cu–Mg, 400 °C, 0–67 ат.% Cu','10.1016/j.intermet.2008.08.004','Не верифицировано замыкание медного угла. Отдельные уточнения Yb-богатых соединений (10.1021/acs.inorgchem.6b01315) не устраняют пробел.','mgre6 mg_cu_corner')
entry('Mg-Yb-Zn','vertical section','J. Alloys Compd. 945, §3, Figs. 1–4','10.1016/j.jallcom.2023.168930','Вертикальный разрез Mg–Zn17Yb3. Охват ограничен.','mzy6 mg_new6')
entry('Mg-Yb-Zn','single specimen','Matsushita et al., abstract, 723 K','10.1016/j.mtcomm.2024.109883','В сплаве Mg97Zn1Yb2 отмечено выделение Mg75Zn7Yb18, ат.%. Это локальный состав выделения.','mg_new6')
entry('Mg-Yb-Zn','predicted','He et al., abstract, USPEX','10.1016/j.intermet.2026.109639','Пять расчётных кандидатов. Экспериментального сечения нет.','mg_new6')
entry('Ca-Mg-Pd','structures','CaTMg2 and CaTCd2, T = Rh, Pd, Pt','10.5560/znb.2013-2317','Включает CaPdMg2. Кристаллографическое исследование конечного набора сплавов.','mgre6')
entry('Ag-Mg-Yb','structures','RE3Ag4Mg12, RE включает Yb','10.1515/zkri-2022-0048','Дополнительное сообщение о структуре с Yb. Из этого не следует полнота равновесной карты.','mgre6 mg_cu_corner')
for system in ('Ag-Mg-Yb','Mg-Pd-Yb','Ca-Mg-Pd'):
    entry(system,'structures','New TiNiSi-type RMgAg and RMgPd, R = Ca, Yb','https://unige.iris.cineca.it/handle/11567/392033','Эквиатомные соединения, отсутствует исчерпывающая карта составов.','mgre6')
entry('Mg-Pd-Yb','structures','Yb4PdMg','10.1515/znb-2012-0111','Не устанавливает равновесия по всему треугольнику.','mgre6')
for system in ('Ag-P-Pt','Cu-P-Pt'):
    entry(system,'binary side','MSI, P–Pt','https://www.msi-eureka.com/preview-html/20.30461.1.1/P-Pt_Binary-Phase-Diagram-Evaluation/','Вопросы к богатой P части бинарной стороны. Не подтверждено полное тройное сечение.','phosphides6')
entry('Ag-P-Pt','structures','Villars et al. 2015, Ag–P–Pt','https://books.google.com/books?id=DSp1BgAAQBAJ','AgPt5P и AgPt2P. Справочник структур.','phosphides6')
entry('Cu-P-Pt','single specimen','Wessely, pp. 59–60','10.34726/hss.2018.52240','SEM-EDS на продукте кристаллизации Pt57Cu23P20.','phosphides6')
entry('Al-C-La','partial by citation','Adachi et al. 1991, §6.2, p. 126, rarecarb.pdf, PDF 133','10.1016/S0168-1273(05)80005-4','Насонов, 1981 и др., 1988, угол Al при 572 °C по вторичной ссылке. Сами авторы обзора оговаривали недоступность работ.','lac nasonov alcphase')
entry('Al-C-La','structures','Roberts 1976, Table 2, p. 595, ref. 1564. nist.pdf, PDF 16','10.1063/1.555540','La3AlC. Совпадает с единственной координатой Villars et al. 2015 #33965. Пределы растворимости в тройной системе не определены.','la3alc la3alcarb la_source')
assert {x['system'] for x in evidence}==set(miss)|{'Al-C-La'}
save('coverage.csv',evidence)
queries=[]
for p in sorted(D.glob('*.jsonl')):
    if p.name=='download.jsonl':continue
    for i,r in enumerate(lines(p),1):
        queries.append(dict(group=p.stem,idx=i,query=r['q'],results=json.dumps(r['results'],ensure_ascii=False)))
save('queries.csv',queries)
dls=lines(D/'download.jsonl')
downloaded={Path(x['path']).name:x for x in dls if x['status']=='ok'}
assets=[]
for n,x in sorted(downloaded.items()):
    assert sha(D/n)==x['sha256'],n
    assets.append(dict(file=n,sha256=sha(D/n),bytes=(D/n).stat().st_size,url=x['url'],retrieved=x['date']))
save('assets.csv',assets)
print('round5_kept',len(kept),'unresolved_prior',len(miss),'sources',len(evidence),'queries',len(queries),'assets',len(assets),'download_failures',sum(x['status']!='ok' for x in dls))

