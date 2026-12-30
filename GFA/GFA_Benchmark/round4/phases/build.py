"""Build crystal lists without accessing outcomes. Run from GFA_Benchmark with python -B round4/phases/build.py."""
from pathlib import Path
import csv,itertools,re,collections,json,hashlib,sys
D=Path(__file__).resolve().parent
B=D.parents[1]
P=B/'round3/phases'
sys.path[:0]=[str(B/'local_lib'),str(B)]
from gfa_bench.phys_phases import phase_from_rows

def load(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,rows):
    with (D/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def formula(f):
    t=re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)',f)
    assert ''.join(a+b for a,b in t)==f
    v={a:float(b or 1) for a,b in t}
    assert len(v)==len(t) and min(v.values())>0
    return {k:100*j/sum(v.values()) for k,j in sorted(v.items())}
def sy(f):return '-'.join(formula(f))
def add(fs,src,link,note,level='core'):
    if link.startswith('10.'):link='https://doi.org/'+link
    for f in fs.split():
        rows.append(dict(system=sy(f),formula=f,source=src,url=link,note=note,level=level))
def admit(s,scope,ref,note):
    el=s.split('-')
    assert el==sorted(el) and len(el)==3
    parts=[r for r in rows if set(r['system'].split('-'))<=set(el)]
    assert {sy(r['formula']) for r in parts if r['level']=='core'}=={s}|{'-'.join(k) for k in itertools.combinations(el,2)},s
    b=sum(r['level']=='core' and len(formula(r['formula']))==2 for r in parts)
    t=sum(r['level']=='core' and len(formula(r['formula']))==3 for r in parts)
    allow.append(dict(system=s,scope=scope,binary_core=b,ternary_core=t,extra=len(parts)-b-t,n_core_including_elements=3+b+t,reference=ref,caution=note))
def select(data,*sides):return [r.copy() for r in data if sy(r['formula']) in sides]
def inv(sys,fs):
    for f in fs.split():
        name,k=f.split('@')
        assert sy(name)==sys
        add(name,'Villars, Cenzual & Gladyshevskii 2015, ISBN 978-3-11-031113-6, '+sys+' #'+k,'https://books.google.com/books?id=DSp1BgAAQBAJ','Структурная запись. Совместное равновесие с другими фазами не предполагается.')
def orchid(s,fs,doi,remark):
    assert (P/(s.upper()+'.html')).exists() or (D/(s.upper()+'.html')).exists()
    assert all(sy(f)==s for f in fs.split())
    add(fs,'ORCHID phase registry 2026, '+s+' / '+doi,'https://data.orchid-project.org/phases/pages/'+s.upper()+'.html',remark)
lmu='https://ac2praktikum.cup.uni-muenchen.de/PDFs/Phasendiagramme/'
A=load(P/'allowlist.csv')
R=load(P/'phases.csv')
S=load(P/'structural.csv')
U=load(P/'structural_allowlist.csv')
assert len(R)==302 and len(S)==414 and S[:302]==R
assert R[:236]==load(B/'branch_H/phases/phases.csv') and R[:178]==load(B/'engine/data/phases.csv')
assert len(A)==19 and len(U)==8
rows=R.copy()
allow=A.copy()
ta='10.1007/s11669-013-0275-5'
add('TaB2 Ta3B4 Ta5B6 TaB Ta3B2 Ta2B','Wind et al. 2014, Table 1 p. 45',ta,'Названия шести бинарных фаз в сводке. Формула Ta2B представляет высокотемпературную Ta2B(1−x) при x=0 как номинал.')
add('Ta2Co7 TaCo2 Ta6Co7 Ta2Co','Wind et al. 2014, Table 1 p. 45',ta,'Включая низкотемпературную Ta2Co7. Политипы TaCo2 объединены. Для μ взята формула из колонки Phase.')
add('TaCo3','Wind et al. 2014, Table 1 p. 45',ta,'Авторы ставят метастабильность под вопрос. Только в дополнительном списке.','extra')
add('TaCoB2 Ta3Co4B7 TaCoB TaCo2B TaCo2B3','Wind et al. 2014, Table 2, §3.1.2, Fig. 1',ta,'τ1–τ4 и τ6 при 1100 °C. Модификации TaCoB объединены. Авторы отвергли Ta3Co5B2, вместо неё обнаружена TaCo2B.')
add('TaCo22B6','Wind et al. 2014, §3.1.2, τ5, citing Steurer et al. 1979',ta,'Ta(2−x)Co(21+x)B6 при 1100 °C, первый конец по возрастанию Ta, x=1. Для литых сплавов указаны другие пределы.')
add('Ta2Co21B6','Wind et al. 2014, §3.1.2, τ5, citing Steurer et al. 1979',ta,'Второй конец при 1100 °C, x=0.','extra')
admit('B-Co-Ta','reviewed_range',ta,'Полное сечение 1100 °C, перечень двойных фаз по табл. 1 с общей стороной B–Co из основного реестра. Для τ5 пределы по отожжённым образцам. Проекция ликвидуса только для области Co ≥50 ат.%.')
er='10.2298/JMMB210317032Z'
add('Al3Er Al2Er AlEr Al2Er3 AlEr2','Zheng et al. 2021, Table 1, Figs. 8, 13',er,'Сторона Al–Er при 400 и 600 °C.')
add('Co2Er Co3Er Co7Er2 Co17Er2','Zheng et al. 2021, Figs. 8 and 13',er,'Объединение сторон сечений 400 и 600 °C. Co2Er подписана при 400 °C. Список Co–Er для B–Co–Er в справочном режиме сохранён отдельно.')
add('Al19Co6Er2 Al9Co3Er2 Al12Co4Er3 AlCo2Er AlCo2Er2 AlCo2Er6 Al3Co3Er14','Zheng et al. 2021, Figs. 8 and 13, pp. 365, 369',er,'τ1–τ7 при 400 и 600 °C. Часть двухфазных границ проведена авторами приближённо.')
add('Al3CoEr2 Al5Co4Er11','Zheng et al. 2021, Fig. 13 p. 369',er,'τ8 и τ9 только при 600 °C.')
add('Al2Co4Er3','Zheng et al. 2021, Figs. 8 and 13, conclusions p. 369',er,'Нижняя граница λ при 22.22 ат.% Al и 33.33 ат.% Er. Формула означает координату границы области гомогенности.')
add('Al4Co2Er3','Zheng et al. 2021, Figs. 8 and 13, conclusions p. 369',er,'Верхняя граница λ при 44.44 ат.% Al, только для расширенного расчёта.','extra')
admit('Al-Co-Er','reviewed_range',er,'Полные сечения 400 и 600 °C. Использовано объединение подписей на рис. 8 и 13. Для λ в основной версии нижняя граница по Al. Обзорная табл. 1 включает дополнительные структуры Co–Er, отсутствующие на сечениях.')
main,approved=rows,allow

rows=S.copy()
allow=U.copy()
orchid('Be-Cu','BeCu Be2Cu','10.1007/s10853-017-1777-z','Идеальные стехиометрии γ (B2) и δ (C15). Реальные поля гомогенности широки. β — неупорядоченный твёрдый раствор.')
add('Be12Zr Be17Zr2 Be5Zr Be2Zr','Assessed Be–Zr phase diagram, LMU, bezr-g1a.pdf, also BeZr-85Sau.tdb',lmu+'bezr-g1a.pdf','Четыре подписи на диаграмме. Пунктирные границы в высокотемпературной части.')
add('Be13Zr','ORCHID / BeZr-06Tok.tdb, 10.1016/j.calphad.2005.09.007','https://data.orchid-project.org/phases/pages/BE-ZR.html','Альтернативная номинальная запись в другой модели для богатого бериллием соединения D23. Не является свидетельством двух различных фаз.','extra')
inv('Be-Cu-Zr','Be15Cu8Zr6@2735')
admit('Be-Cu-Zr','structural_only','Villars et al. 2015, Be-Cu-Zr','Единственная позиция справочника. Реальные составы фаз Be–Cu могут отклоняться от номинальных. Сторона Cu–Zr наследуется без изменения.')
orchid('Ag-P','Ag3P11 AgP2','10.1007/BF02881270','Два фосфида в принятой бинарной оценке. Переменное давление паров P.')
add('AgPt','Hart et al. 2017, L1₁','10.1016/j.actamat.2016.10.053','Номинал эквиатомного упорядоченного соединения. Старая интерпретация при 53 ат.% Pt не добавлена второй точкой.')
add('Pt5P2 PtP2','P–Pt, two reported phosphides. Schmitt et al. 2023, MSI 20.30461.1.1 and Canfield 2025, slide 86','https://www.msi-eureka.com/preview-html/20.30461.1.1/P-Pt_Binary-Phase-Diagram-Evaluation/','Известные номинальные фосфиды. Фазовые равновесия со стороны фосфора определены не полностью.')
inv('Ag-P-Pt','AgPt5P@5603 Ag0.25Pt0.5P0.25@6345')
admit('Ag-P-Pt','structural_only','Villars et al. 2015, Ag-P-Pt','Две структурные точки. Равновесие стороны Pt–P при высоких содержаниях P также неполно.')
add('Ca9Pd Ca3Pd Ca5Pd2 Ca3Pd2 CaPd CaPd2 CaPd5','Ca–Pd, Journal of Phase Equilibria 13(1), 1992, reproduced by LMU',lmu+'capd-g1a.pdf','Семь подписанных линейных соединений. Участок около CaPd5 с вопросительным знаком и пунктирными границами.')
orchid('Mg-Pd','Mg2Pd Mg3Pd Mg4Pd Mg5Pd2 Mg6Pd Mg79Pd21 Mg9Pd11 MgPd MgPd2 MgPd3','SGTE MgPd-24Gie.tdb','Все десять номиналов фаз, устойчивых в расчётной бинарной диаграмме SGTE. В модели x(Pd)=0.201 и 0.215 для Mg4Pd и Mg79Pd21, использованы номиналы названий.')
inv('Ca-Mg-Pd','CaMgPd@40421 Ca0.94Mg2.06Pd@59755 Ca4MgPd@59572')
admit('Ca-Mg-Pd','structural_only','Villars et al. 2015, Ca-Mg-Pd','Три структурные позиции и сторона Ca–Mg из предыдущего реестра. Координаты Ca–Pd по диаграмме 1992 г., Mg–Pd по расчётной оценке.')
orchid('Pd-Yb','Pd21Yb10 Pd2Yb Pd2Yb5 Pd3Yb Pd4Yb3 Pd5Yb3 Pd7Yb PdYb PdYb3','10.1016/j.matpr.2019.08.196','Все девять номиналов в бинарной оценке. Высоко- и низкотемпературные полиморфы сведены к одной точке.')
add('YbPdMg','Intermetallic rare earth (RE) magnesium compounds REPdMg and RE2Pd2Mg, single-crystal XRD','10.1016/S0966-9795(02)00189-9','Подтверждена эквиатомная фаза TiNiSi, Pnma. Нет основания переносить состав RE2Pd2Mg на Yb.')
add('Yb4PdMg','Segregation of Calcium and Magnesium into Different Substructures, single-crystal XRD','10.1515/znb-2012-0111','Тип Gd4RhIn, монокристальный анализ Yb4PdMg.')
admit('Mg-Pd-Yb','structural_only','10.1016/S0966-9795(02)00189-9, 10.1515/znb-2012-0111','Две подтверждённые тройные координаты из оригинальных работ. Соответствующий блок справочника 2015 г. не проверен. Стороны Mg–Yb и Mg–Pd общие с другими системами.')
struct,stallow=rows,allow

rows=select(S,'Ag-Mg','Ag-Y','Mg-Y','Cu-Mg','Cu-Yb','Mg-Yb')
allow=[]
ag='10.1016/j.jallcom.2023.169312'
add('MgAgY MgAg2Y Mg3Ag10Y4','Xiang et al. 2023, Fig. 3, 400 °C',ag,'Три именованные тройные области в исследованном секторе, номиналы по подписям.')
centers=[]
for i,(x,y) in enumerate([(261,1126),(446,1041),(553,898),(531,1037)],1):
    a=(1236-y)/1112
    u=(x-120)/1284-a/2
    c=[round(a*100,2),round((1-a-u)*100,2)]
    c.append(round(100-sum(c),2))
    f='Ag'+str(c[0])+'Mg'+str(c[1])+'Y'+str(c[2])
    centers.append(dict(label='tau'+str(i),px=x,py=y,Ag=c[0],Mg=c[1],Y=c[2],source='ag3.jpg'))
    add(f,'Xiang et al. 2023, Fig. 3, 400 °C, τ'+str(i),ag,'Оценка центра серой области по рисунку при двух чтениях. Координаты округлены до сотых для вычислений, не отражают точность эксперимента.')
write('ag3_readings.csv',centers)
admit('Ag-Mg-Y','partial_section',ag,'Только Y <50 ат.% при 400 °C. Три именные области и четыре центра с рис. 3. При 500 °C τ1–4 не обнаружены. Бинарные стороны взяты из структурного режима.')
cu='10.1016/j.intermet.2008.08.004'
add('YbCu9Mg2','De Negri et al. 2008, abstract, Fig. 1, τ1',cu,'Ранее известная Cu-богатая фаза отмечена за пределами изученного сектора.')
add('Yb0.55Mg0.45Cu2 Yb2Cu2Mg Yb4CuMg Yb23Cu7Mg4 Yb2Cu0.2Mg0.8','De Negri et al. 2008, abstract, Fig. 1, τ2–6',cu,'Сечение 400 °C при 0–67 ат.% Cu. Для τ2 и τ4 первые концы, x=0.45 и x=0. Структуры τ3 и τ6 на момент исследования не установлены.')
add('Yb0.37Mg0.63Cu2 Yb4Cu0.75Mg1.25','De Negri et al. 2008, abstract, Fig. 1, τ2 and τ4',cu,'Вторые концы (Yb1−xMgx)Cu2 и Yb4Cu1−xMg1+x, x=0.63 и 0.25.','extra')
admit('Cu-Mg-Yb','partial_section',cu,'В 0–67 ат.% Cu при 400 °C найдены пять соединений, шестое Cu-богатое τ1 подписано за границами. Отсутствие других фаз там не установлено.')
zn='10.1016/j.jallcom.2023.168930'
orchid('Mg-Zn','MgZn2 Mg12Zn13 Mg2Zn11 Mg2Zn3 Mg51Zn20','10.1016/j.calphad.2013.07.007','Пять номиналов из одной оценки. В других моделях могут встречаться обозначения MgZn и Mg7Zn3.')
add('YbZn YbZn2 Yb3Zn11 Yb13Zn58 Yb2Zn17 YbZn11','Yb–Zn phase diagram, LMU, ybzn-g1a.pdf',lmu+'ybzn-g1a.pdf','Шесть номиналов по диаграмме. α- и β-YbZn2 объединены.')
add('Mg29Zn61Yb10','J. Alloys Compd. 945, 168930, §3 and Figs. 1–4',zn,'Стабильный аппроксимант, XRD и приблизительный состав. Вертикальный разрез Mg–Zn17Yb3.')
add('Mg38Zn54Yb8','J. Alloys Compd. 945, 168930, §3 and Figs. 1–4',zn,'Метастабильный квазикристалл, только дополнительный сценарий.','extra')
admit('Mg-Yb-Zn','partial_vertical',zn,'Вертикальный разрез Mg–Zn17Yb3. Только один подтверждённый стабильный тройной аппроксимант. Источник также изучает стеклообразование, отдельный от источников Dmax. Для метастабильной Mg51Zn20-подобной фазы нет установленной тройной формулы.')
partial,pa=rows,allow

checks=[]
sides=[]
coordinates=[]
for scenario,name,data,als,base,baseals in [
 ('reviewed','phases',main,approved,R,A),
 ('structural','structural',struct,stallow,S,U),
 ('partial','partial',partial,pa,[],[])]:
    assert data[:len(base)]==base and als[:len(baseals)]==baseals
    assert len(set(r['system'] for r in als))==len(als)
    for line,r in enumerate(data,2):
        assert set(r['system'].split('-'))==set(formula(r['formula']))
        coordinates.append(dict(registry=scenario,line=line,**r,at_percent=json.dumps(formula(r['formula']))))
    for a in als:
        s=a['system']
        el=s.split('-')
        for mode in ('binary','core','extended'):
            nn,v=phase_from_rows(el,data,mode=mode)
            n=3+int(a['binary_core'])+(mode!='binary')*int(a['ternary_core'])+(mode=='extended')*int(a['extra'])
            assert n==len(nn) and max(abs(v.sum(1)-1))<1e-12,(s,mode,n,nn)
            if a in baseals:
                oldn,oldv=phase_from_rows(el,base,mode=mode)
                assert nn==oldn and (v==oldv).all()
            checks.append(dict(registry=scenario,system=s,mode=mode,n=n,prior_unchanged='yes' if a in baseals else 'n/a',validated=True))
        if a in baseals:continue
        for k in itertools.chain(itertools.combinations(el,2),[el]):
            subset=[r for r in data if set(r['system'].split('-'))==set(k)]
            names=[r['formula'] for r in subset if r['level']=='core']
            assert names
            sides.append(dict(registry=scenario,system=s,subset='-'.join(k),n_core=len(names),formulas='|'.join(names),extra='|'.join(r['formula'] for r in subset if r['level']=='extra'),sources='|'.join(dict.fromkeys(r['source'] for r in subset)),urls='|'.join(dict.fromkeys(r['url'] for r in subset))))
    write(name+'.csv',data)
    write(('' if name=='phases' else name+'_')+'allowlist.csv',als)
    print(scenario,len(data),len(als),[r['system'] for r in als[len(baseals):]])
write('compositions.csv',coordinates)
write('checks.csv',checks)
write('side_audit.csv',sides)
assets=[]
for line in (D/'download.jsonl').read_text(encoding='utf-8').splitlines():
    z=json.loads(line)
    if z['status']!='ok':continue
    p=D/Path(z['path']).name
    assert sha(p)==z['sha256']
    assets.append(dict(file=p.name,source=z['url'],sha256=z['sha256'],retrieved=z['date']))
write('assets.csv',assets)
names=['phases','allowlist','structural','structural_allowlist','partial','partial_allowlist','compositions','side_audit','assets','checks','ag3_readings']
(D/'sha256.json').write_text(json.dumps({f+'.csv':sha(D/(f+'.csv')) for f in names},indent=2)+'\n',encoding='utf-8')

