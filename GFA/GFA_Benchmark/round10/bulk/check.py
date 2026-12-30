# -*- coding: utf-8 -*-
r"""Ручная разметка. Из GFA_Benchmark: ..\.venv\Scripts\python.exe -B round10\bulk\check.py [--write]."""
import csv,re,json,collections,itertools,hashlib,math,sys,io
from pathlib import Path
from decimal import Decimal
D=Path(__file__).resolve().parent
root=D.parent.parent
assert Path.cwd().resolve()==root
sys.path.insert(0,str(root/'local_lib'))
import pymupdf as pm
def read(path,sep=','):
    with Path(path).open('r',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
ids=[7,8,9,10,47,48,50,56,58,67,70,71,72,85,91,107]
active={int(u["№"]):u for u in read("literature_request/Очередь_09.csv",";")}

blocked7=set(json.loads(Path("round7/design.json").read_text("utf-8-sig"))['excluded'])
skip={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348','10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
excluded4={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
D06=[r for r in read("data/bulk.csv") if r['source']=='D06' and r['reference'].lower()not in skip and r['system_bulk']not in excluded4]
assert len(D06)==845
subsets={'-'.join(tr)for r in D06 for tr in itertools.combinations(sorted(json.loads(r['composition'])),3)}
blocked=blocked7|subsets
assert len(blocked)==762 and sorted(blocked)==Path('round8/mining/excluded.txt').read_text('utf-8-sig').splitlines()
strict=set(r['system']for r in read('round8/observations.csv'))
ctrl={'Ag-P-Pt'}
assert len(strict)==9 and blocked.isdisjoint(strict|ctrl) and not strict&ctrl
assert blocked|strict|ctrl==set(r['system']for r in read('round8/light/excluded.csv'))

def formula_key(f):
    assert ''.join(e+n for e,n in re.findall(r'([A-Z][a-z]?)([0-9.]+)',f))==f,f
    return tuple(sorted((e,round(float(n),6))for e,n in re.findall(r'([A-Z][a-z]?)([0-9.]+)',f)))
prior=collections.defaultdict(list)
for tag,path,sep in [('R8','round8/Резерв.csv',';'),('W1–15','round9/w15/Ночной_резерв.csv',';'),('R6','round6/bounds_verified.csv',',')]:
    for j,row in enumerate(read(path,sep),2):
        f=row.get('formula',row.get('Состав, ат.%','')).replace(',','.')
        if tag=='R6' and row['system'] not in {'B-Fe-P','Nb-Ni-Sb'}: continue
        try: prior[formula_key(f)].append(f'{tag}:{j}')
        except AssertionError: print('old expression',f)
papers={}
obs=[]
def P(i,pages,finding,decision):
    papers[i]=[pages,finding,decision]
def n(x):return f'{x:.10f}'.rstrip('0').rstrip('.')
def cu(b,x,m):return 'Cu'+n(b*(1-x/100))+'Zr'+n((100-b)*(1-x/100))+m+n(x)
def add(i,f,m,g,k,loc,note,d='',b='',test='',other='',orig=''):
    ky=formula_key(f)
    s='-'.join(e for e,x in ky)
    assert len(ky)==len(set(e for e,x in ky))==3 and min(x for e,x in ky)>0
    a=sum(x for e,x in ky)
    assert abs(a-100)<0.00001 or i==58 and abs(a-99.9)<0.0001,(i,f,a)
    assert bool(d)==(k=='exact') and (not d or (g=='rod' and not b))
    assert not b or g=='rod'
    mask='blocked762' if s in blocked else 'R8' if s in strict else 'control' if s in ctrl else 'open'
    obs.append(dict(id=i,system=s,formula=f,sum_atpct=n(a),label=orig or f,method=m,geometry=g,kind=k,Dmax_mm=d,bound_mm=b,rod_test_mm=test,other_dimension=other,locator=loc,comment=note,mask=mask,previous_rows=' | '.join(prior.get(ky,[])),url='https://doi.org/'+active[i]['DOI']))
P(7,'PDF 2–3 (514–515), §2–3, рис. 1, табл. 1 и сноска','Для (Ni8Nb5)100−xSbx при x=0,2/0,5/1 ат.% прямо указаны три критических диаметра 3/3/3 мм. При x=2/3/5/7,7 и на двух других основах с 1% Sb при 3 мм видны пики.','3 точных, 0 неравных пар. Ещё шесть условных верхних границ. Не считать Lu независимой серией.')
m='Всасывание в водоохлаждаемую Cu-форму, XRD сечения'
for x in [.2,.5,1,2,3,5,7.7]:
    f=f'Ni{n(8*(100-x)/13)}Nb{n(5*(100-x)/13)}Sb{x}'
    pos=x<=1
    add(7,f,m,'rod','exact' if pos else 'fail',f'PDF 2 рис. 1 Sb{x}'+(' и PDF 3 табл. 1 d, сноска' if pos else ''),'Гало. d указан как critical BMG formation diameter. Температуры относятся к ленте.' if pos else 'Пики поверх гало. Меньшие диаметры не установлены.',d=3 if pos else '',b='' if pos else '<3',test=3,orig=f'(Ni8Nb5){n(100-x)}Sb{x}')
for y in [59.5,62]:
    add(7,f'Ni{n(y*.99)}Nb{n((100-y)*.99)}Sb1',m,'rod','fail','PDF 2 рис. 1, две верхние кривые, §3','Отмечены пики Брэгга. Другие основы без концентрации Sb в строки не переносились.',b='<3',test=3,orig=f'(Ni{y}Nb{n(100-y)})99Sb1')
P(9,'PDF 2–4 (38–40), табл. 1, рис. 1, 3–4, переход 38→39','Все 13 меток Xu [117] равны Zc клина. В таблице 19 составов для клиньев. При отдельных испытаниях Ø1 мм аморфны три состава. При 1,2 мм остался аморфным только Mg85.35Ni9.09Ca5.56.','0 индивидуальных численных Dmax. В цилиндрах ≥1,2 и два ≥1 мм, у последних верхняя граница условна. Не пересчитывать из Zc.')
w=[(80,10,10,'<50'),(84,5,11,'<50'),(84,6,10,'<50'),(84,9,7,610),(84,10,6,450),(85,5,10,410),(85,7.5,7.5,150),(85.35,9.09,5.56,870),(86,4,10,290),(86,5,9,'<50'),(86,6,8,130),(86,8,6,690),(86,9,5,780),(86,10,4,620),(88,4,8,'<50'),(88,5,7,50),(88,7,5,410),(88,8,4,100),(90,6,4,'<50')]
wedges={}
for j,(mg,ni,ca,z) in enumerate(w,1):
    f=f'Mg{mg}Ni{ni}Ca{ca}'
    add(9,f,'Cu-клин 10:1, 650 °C, SEM и XRD','wedge','Zc',f'PDF 2 табл. 1, строка {j}',{14:'На рис. 3c Ni10 на самой панели, Ni12 в подписи даёт 102 ат.%.',16:'Сноска к 50 мкм. Композит с α-Mg до 500 мкм.'}.get(j,'Толщина клина.'),other=f'Zc={z} µm')
    if type(z)==int: wedges[f]=z
xu=read("round9/w10/maps/crossref.csv")
assert len(wedges)==len(xu)==13 and all(wedges[r['formula']]==Decimal(r['label_S1_mm'])*1000 for r in xu)
for f in ['Mg85.35Ni9.09Ca5.56','Mg86Ni9Ca5','Mg86Ni8Ca6']:
    pos=f.startswith('Mg85')
    add(9,f,'Обратное литьё под давлением, форма Cu, Tl+30 °C, SEM/XRD центра','rod','success','PDF 2 правая колонка → PDF 3 вверху слева'+(', рис. 3a и PDF 4 рис. 4b' if pos else ''),'1 и 1,2 мм аморфны, XRD 1 мм, сжатие 1,2 мм.' if pos else '1 мм аморфен. Только первый состав остался аморфным при 1,2 мм по тексту. Условно [1,1.2), без отдельной кривой и явного списка неудач при 1,2 мм.',b='>=1.2' if pos else '>=1',test='1|1.2' if pos else '1')
P(47,'PDF 2–4 (101907-1–3), табл. I–II, рис. 1, обсуждение','Стержни Ø3 мм. На Cu64Zr36 при 1 и 2 ат.% Mo или Ta указана аморфность по XRD нижней части. На Cu61,8Zr38,2 в графе Mo,Ta стоит none без номиналов.','По два положительных размера на добавку, максимумы отсутствуют. Для Nb, Sn, Ag действует маска.')
m='Всасывание в Cu-форму, XRD нижней части'
for base,opts in [(64,dict(Mo=[1,2],Ta=[1,2],Nb=[1,2],Sn=[1],Ag=[1,2,3])),(61.8,dict(Nb=[1.5,2.5],Sn=[2],Ag=[2,3]))]:
    for el,xs in opts.items():
        for x in xs:
            add(47,cu(base,x,el),m,'rod','success',f'PDF 2 табл. I, PDF 3 табл. II {el} x={n(x/100)}','Табл. I и II согласованы по конкретным x. Для Ag неопределённое продолжение диапазона не учтено. XRD дна не исключает кристаллы в центре.',b='>=3',test=3,orig=f'(Cu{base}Zr{n(100-base)}){n(100-x)}{el}{x}')
for el,x in [('Nb',3),('Sn',1),('Sn',3)]:
    add(47,cu(61.8,x,el),m,'rod','fail','PDF 3 рис. 1','Пики вне области аморфных образцов табл. I.',b='<3',test=3,orig=f'(Cu61.8Zr38.2){n(100-x)}{el}{x}')
P(58,'PDF 1–4 (39–42), §§3–5, рис. 2a,b и 3, табл. 1','Основа Cu6Zr5. При Ø3 мм Ta1 есть в таблице и показан на XRD/DSC. У Ta2 пик около 40° и нет строки в таблице. Для Mo1 и Mo2 видны пики. Текст результатов по Mo противоречит аннотации и заключению.','Только испытание Ø3 мм. Сумма долей при 2 ат.% равна 99,9. Не объединять с №47 или патентом.')
m='Всасывание в Cu-форму, XRD и термоанализ'
for el in ['Ta','Mo','Sn','Nb']:
    for x in [1,2]:
        f=('Cu54Zr45' if x==1 else 'Cu53.45Zr44.45')+el+str(x)
        mo=el=='Mo'
        ta2=el=='Ta' and x==2
        a='Пики, §4 и PDF 4 вверху подтверждают кристаллы. Аннотация и §5 противоречат результатам.' if mo else 'Узкий пик, нет в табл. 1. Неоднозначный образец, знак границы не присваивался.' if ta2 else 'Указан в табл. 1, соответствует кривой на рис. 3.'
        add(58,f,m,'rod','conflict' if ta2 else 'fail' if mo else 'success','PDF 2 рис. 2'+('b' if mo else 'a')+', PDF 3 табл. 1, рис. 3a',a+(' Сумма 99,90 по графику, оставлена.' if x==2 else ''),b='' if ta2 else '<3' if mo else '>=3',test=3)
for el in ['Ag','Ti','Al']:
    for x,base in [(8,'Cu50.2Zr41.8'),(8.3,'Cu50.0Zr41.7'),(9,'Cu49.6Zr41.4')]:
        if el=='Ag' and x==8.3:continue
        add(58,base+el+str(x),m,'rod','success','PDF 3 табл. 1','Округление по таблице. Для Ag и Ti на рис. 2c на один знак больше. Приведена одна версия.',b='>=3',test=3)

P(8,'PDF 2, 6–7, 10, §3–5, табл. 1, рис. 7c и 8a','Fe80B13P7, J-Quenching. По штангенциркулю и XRD 1,10 мм, в подписи 7c и выводах 1 мм. Это изготовленный аморфный стержень. У Fe80P20−xBx при x=4, 8, 12 и 16 на Ø1 мм видны пики в приложении S1.','Вне R8 по маске B-Fe-P. Предельный размер не заявлен. Лист 0,83 мм и лента 22 мкм отдельно.')
m='J-Quenching, кварц и холодная вода'
for x in [4,8,12,16]:
    fail=x in [4,16]
    add(8,f'Fe80P{20-x}B{x}',m,'rod','fail','PDF 6 §3, первый абзац, FePBSupp.pdf с. 2 рис. S1','Полная кристаллизация.' if fail else 'Слабые кристаллические пики, сверены с рис. S1 и текстом дополнения.',b='<1',test=1)
for x in [7,9,11]:
    add(8,f'Fe80P{20-x}B{x}',m,'unspecified','nominal','PDF 6 §3, первый абзац','Назван в дополнительном поиске без отдельного результата и диаметра.')
add(8,'Fe80B13P7',m,'rod','success','PDF 2 табл. 1, PDF 6 §3, рис. 7c2, 8a и PDF 7 §4','Штангенциркуль и XRD 1,10 мм. Подпись 7c и выводы 1 мм, один результат. Лист изготовлен другим способом.',b='>=1.1',test=1.1)
P(10,'PDF 2–4, §§2.1–2.3, 3.1, рис. 1–3 и табл. 1','Рентгенография поперечных сечений середины стержней. При Ø2 мм S1/2/3/4 частично кристалличны, при Ø3 есть пики S1/2/3. У S0,5/1,5/2,5 при Ø2 ДСК даёт 89/96/97% стекла.','Ни одного точного Dmax. Верхние границы для четырёх по XRD при допущении монотонности. Другие три только ДСК. Образцы 0,5 мм — пластины.')
m='Всасывание в охлаждаемую водой форму Cu, XRD сечения середины, ДСК'
for x,vol in zip([.5,1,1.5,2,2.5,3,4],[89,99,96,93,97,99,34]):
    xrd=x in (1,2,3,4)
    both=x in (1,2,3)
    info='Частичная кристаллизация. '+('B2-CuZr, при 3 мм также есть пики.' if both else 'Cu10Zr7 и другие фазы.') if xrd else 'Кривой XRD для стержня нет. Доля по ДСК приближённая, верхний порог не присвоен.'
    add(10,cu(50,x,'S'),m,'rod','fail' if xrd else 'DSC','PDF 4 рис. 2a,b, табл. 1'+(', PDF 3 §3.1 рис. 1b'+(',c' if both else '') if xrd else ''),f'Vglass(2 мм) ≈ {vol}%. '+info,b='<2' if xrd else '',test='2|3' if both else '2',other='plate 500 µm, DSC reference')
P(50,'PDF 2–4 (100–102), §2, рис. 1–2, табл. 1–2, текст с. 101','Единственный Ø2 мм. Для микроснимков в тексте x=0/4,5/10/14, в подписи 0/2,5/10/14, на панелях 0/4,5/7,5/14. Сумма долей на 2b равна 99 ат.%. При Zn14 только почти аморфное состояние.','Нет максимумов. Панель 2c предположительно повторяет Zn10 у Wu 2015. Место вырезки в №50 не указано. Не заводить Zn7,5 как новый состав.')
for x in [1.5,2.5,4.5,7,10,14]:
    info={1.5:'В составе серии, нет отдельной микрофотографии.',2.5:'В подписи 2b и в начале обсуждения, но не совпадает с маркировкой образца и перечнем в тексте.',4.5:'В тексте и на 2b. На панели Cu47.25Zr47.25Zn4.5 даёт 99. Состав в строке по §2 и таблице 1. По маркировке 2b присутствуют кристаллы, подпись даёт Zn2.5.',7:'На рис. 1 только лента. Не отождествлять с Zn7.5 на рис. 2c.',10:'В тексте и подписи 2c, но на самой панели Cu46.25Zr46.25Zn7.5. Видна фаза B2. Подозрение на повтор из Wu 2015 рис. 2f.',14:'На панели 2d надпись Amorphous phase, в тексте almost fully amorphous. Не доказано полное стекло по сечению.'}[x]
    add(50,cu(50,x,'Zn'),'Литьё впрыском, оптическая микроскопия на части составов','rod','sample' if x in (1.5,7) else 'conflict','PDF 2 §2, PDF 3 рис. 1, последний абзац слева → справа, PDF 4 рис. 2',info,test=2)
P(56,'PDF 2–5, §§2–3.2, табл. 1, рис. 1b,c, 2–4c, PDF 6–7','Se0,5 критический Ø2 мм, XRD сечения и TEM. Se1/2/4 кристаллизуются при 1 мм. Для Se3 при 1 мм в §3.1 указано почти аморфное состояние и пики, на рис. 4c — аморфное. При 2 мм явно кристаллическое.','Один точный и четыре границы, совпадают с CN120210694A. Для Se3 бесспорно <2 мм, при допущении по тексту <1 мм. Ряд 0,05 мм не доказан для стержней.')
for x,eds in zip([.5,1,2,3,4],['49.97/49.56/0.47','49.59/49.47/0.94','49.27/48.82/1.91','48.52/48.34/3.14','48.14/47.75/4.11']):
    info={.5:'Размер назван критическим при описании TEM, рис. 2–3. Гало при 1 и 2 мм.',3:'При 1 мм серые метки и плечо, в тексте nearly full и пики у всех, кроме Se0,5. Метка аморфности на рис. 4c противоречит §3.1. При 2 мм пики бесспорны.'}.get(x,'Явные пики при 1 мм.')
    add(56,cu(50,x,'Se'),'Всасывание в дуговой печи, XRD поперечного сечения, для Se0,5 TEM','rod','exact' if x==.5 else 'conflict' if x==3 else 'fail','PDF 2 табл. 1 и §3.1, PDF 3 рис. 1b,c и текст, PDF 4 рис. 4c',info+' EDS (Cu/Zr/Se) '+eds+' ат.%.',d=2 if x==.5 else '',b='' if x==.5 else '<2' if x==3 else '<1',test='1|2' if x in (.5,3) else '1',other='ribbon 0.05 mm')

P(48,'PDF 1–2 (199–200), §2–3, рис. 1, табл. 1, PDF 4 (202) §4 п.1','Gd65Fe20Al15, Gd65Fe15Al20 и Gd70Fe15Al15 имеют максимумы 2/1/1 мм по табл. 1 и XRD. Впрыск в цилиндрические Cu-формы 1–3 мм.','3 точных, 2 неравные пары. Все были в резерве R8. Других индивидуальных пределов нет.')
for j,(f,d) in enumerate([('Gd65Fe20Al15',2),('Gd65Fe15Al20',1),('Gd70Fe15Al15',1)]):
    add(48,f,'Впрыск в цилиндрические формы Cu, XRD','rod','exact',f'PDF 2 рис. 1{"abc"[j]}, табл. 1 строка {j+1}, PDF 4 вывод 1','Гало без определяемых кристаллических пиков. Колонка dmax явно определена как максимальный диаметр.',d=d,test=d)
P(67,'PDF 2–3 (201912-1–2), методика справа, рис. 1–2, табл. I','Ca60Mg25Ni15 отлит на воздухе в конус высотой 45 мм с диаметрами 6 и 15 мм. Рентгенограммы сечений 9, 11 и 13 мм аморфны. ДСК края при 14 мм указывает на частичную кристаллизацию.','13 мм относятся к конусу. Отдельных цилиндров нет. Другие строки табл. I из литературы.')
add(67,'Ca60Mg25Ni15','Заливка на воздухе в форму Cu, XRD срезов и ДСК','cone','section','PDF 2 методика справа, PDF 3 рис. 1–2, табл. I стр. 2','Указано Dmax=13 мм. Диски толщиной около 2 мм вырезаны из одного типа конических слитков. При 13 мм и центр, и край по ДСК аморфны, на краю 14 мм смесь.',other='Dcone=13 mm; test 9|11|13|14 mm; cone 6–15 mm, height 45 mm')
for f,d,ref in [('Ca65Mg15Zn20',15,17),('Ca65Mg20Ag15',4,21),('Ca60Al30Mg10',2,22),('Ca60Al30Ag10',2,22),('Ca63Al32Cu5',2,22),('Ca60Al30Zn10',1.5,22)]:
    add(67,f,'Сводные данные, первичный протокол в другой работе','unspecified','secondary',f'PDF 3 табл. I, ссылка {ref}','Без нового эксперимента. Последняя строка таблицы с двумя элементами пропущена.',other=f'Dmax_literature={d} mm')
P(70,'PDF 1–2 (198–199), §2, первое предложение §3, рис. 1a','Hf55Co25Al20. Описана попытка получить Ø2 мм в Cu-форме. XRD и утверждение об аморфности до отжига относятся к ленте, в начале §3 ошибочно Hf60.','Только попытка. Исход стержня не подтверждён. 2–5 нм относятся к выделениям после отжига.')
add(70,'Hf55Co25Al20','Литьё в Cu-форму','rod','attempt','PDF 1 §2, PDF 2 §3 и рис. 1a','Попытка отливки. Не переносить на неё XRD ленты. В §3 в формуле ленты Hf60Co25Al20 (сумма 105), в §2 и подписи к рис. 1 Hf55.',test=2,other='ribbon ~30 µm')
P(71,'PDF 1–5 (753–757), §§2–4, рис. 2, 4, 5 и 6','Ni57Ta38P5 при x=40. В §3 все испытанные при 1 мм цилиндры аморфны по XRD, рис. 5 подтверждает x=40 при 1 мм. При 2 мм микро-XRD центра показывает Ni3Ta и фосфиды.','Один тройной Ta-состав с 1 ≤ D < 2 мм. Нет отдельной XRD-кривой при 1 мм и численного предела. Внутренние x четверные.')
m='Литьё под Ar в Cu-форму, XRD, микро-XRD 0,1 мм'
add(71,'Ni57Ta38P5',m,'rod','interval','PDF 2 §3 рис. 2 x=40, PDF 3 текст внизу, PDF 4 рис. 5–6 и текст','1 мм аморфен согласно общему выводу XRD и указанию состава на рис. 5. При 2 мм пики в центре. Рис. 5 и 6 — электрохимия. В выводах до 2 мм относится ко всей серии.',b='[1,2)',test='1|2',orig='[Ni-(40−x)Nb-xTa]0.95-5P, x=40')
add(71,'Ni55Nb40P5',m,'rod','success','PDF 2 §3, рис. 2 нижняя кривая','Контроль подписан отдельно Ni-40Nb-5P без множителя 0,95. На 2 мм гало в центре. Система исключена.',b='>=2',test=2,orig='Ni-40Nb-5P')
P(72,'PDF 1–4 (73–76), приготовление, рис. 1, 2 и 4','(Ni62Nb38)97S3 фигурирует на ДСК. Общая методика всасывания в Cu-формы не содержит его геометрии или размера. На рис. 1а Pd31Ni42S27 стержень Ø750 мкм. На рис. 1b Ti75Ni17S8 пластина 500 мкм.','Ни одного допустимого Dmax. Непубликовавшееся измерение 3 мм из другого источника не подтверждено.')
m='Всасывание в охлаждаемые водой Cu-формы'
add(72,'Ni60.14Nb36.86S3',m,'unspecified','DSC','PDF 1 подготовка, PDF 3 рис. 4, нижняя синяя кривая и абзац справа','Геометрия и размер не сообщены. В перечне исходных элементов на с. 73 Nb отсутствует. Не смешивать с Ni58Nb39S3.',orig='(Ni62Nb38)97S3')
add(72,'Pd31Ni42S27',m,'rod','success','PDF 2 рис. 1a, вставка и текст слева','Синхротронная XRD стержня. Максимум не назван. Маска истории.',b='>=0.75',test=.75)
add(72,'Ti75Ni17S8',m,'plate','thickness','PDF 2 рис. 1b и текст вокруг перехода между колонками','Критическая толщина пластины, синхротронная XRD.',other='Tc=500 µm')
P(85,'PDF 2–5 (124–127), §§3.1–3.2 и 4.3, рис. 1, 4–5, табл. 2','Для Al86Ni9Er5 по табл. 2 указаны 408 мкм. Клин 5°, XRD кончика. Подпись рис. 5 называет Dc диаметром, §4.3, табл. 2 и рис. 4 определяют его как толщину.','Все 9 значений у разных троек относятся к клиньям. Нет XRD каждого критического сечения и нет цилиндров.')
for j,(f,d) in enumerate([('Al86Ni9Y5',695),('Al86Co9Y5',554),('Al86Fe9Y5',426),('Al86Ni9La5',486),('Al86Ni9Ce5',567),('Al86Ni9Sm5',619),('Al86Ni9Gd5',648),('Al86Ni9Er5',408),('Al86Ni9Pr5',305)],1):
    add(85,f,'Клиновая форма 5°, XRD кончика','wedge','thickness',f'PDF 2 §§3.1–3.2, PDF 3 рис. 1, PDF 5 табл. 2 строка {j}, рис. 4–5','Dc как critical thickness. Один и тот же параметр на двух рисунках.',other=f'Dc={d} µm')
P(91,'PDF 1–2 (1369 справа и 1370), метод и рис. 1, PDF 3 (1371) левая колонка','Al70(Fe,Co,Ni,Cu)20M10. Матрица 4×9, одновалковая закалка ленты толщиной около 0,02 и шириной 1 мм. В приложении 3579 все 13 совпадений, включая 5 спорных номиналов, приходятся на открытые кружки аморфных лент.','Только ленты. Совпадение меток с толщиной не доказывает прямое копирование записей и не даёт ни одного Dmax.')
pending={r['formula']:r['secondary_rows']for r in read('round9/w10/supp/pending.csv') if r['formula'].startswith('Al70')}
assert len(pending)==5
for e,seq in dict(Fe='CAACCCCCC',Co='AAACCCCCC',Ni='AAAAAMMAC',Cu='MAAACCMAC').items():
    for elem,tag in zip('Ti Zr Hf V Nb Ta Cr Mo W'.split(),seq,strict=True):
        f=f'Al70{e}20{elem}10'
        add(91,f,'Одновалковая закалка, XRD и электронная дифракция, ПЭМ','ribbon',dict(A='amorphous',M='mixed',C='crystalline')[tag],f'PDF 1 метод справа и PDF 2 рис. 1, строка {e}, столбец {elem}',dict(A='Открытый круг.',M='Полузакрашенный круг.',C='Закрашенный круг.')[tag]+(' Метка '+pending[f] if f in pending else ''),other='thickness ~0.02 mm, width 1 mm')
assert {r['formula'] for r in obs if r['id']==91 and r['kind']=='amorphous'}>=pending.keys()
P(107,'PDF 1–4 (4250–4253), §II, §III, рис. 5–7 и вывод','Nd60Fe30Ga10 при x=10. Индукция в кварце, избыточное давление He в Cu-форму. При Ø1 мм XRD показывает преобладание кристаллов, Nd и NdGa6. Других диаметров нет.','Условная верхняя граница <1 мм. Патентное Ø2 мм для магнитных испытаний отдельное. Промежуточные добавки дают четверные составы.')
for x in [0,10]:
    add(107,'Nd60Fe30Ga10' if x else 'Nd60Fe30Al10','Индукция, заполнение Cu-формы под избыточным давлением He, XRD','rod','fail',f'PDF 1 §II, PDF 3 рис. 6–7 x={x}','Пики Nd, NdGa6 и неидентифицированные. Преобладание кристаллов. По ДСК есть остаточная кристаллизация при 763 K.' if x else 'Контроль. ПЭМ рис. 5 показывает кристаллиты 5–20 нм в аморфной матрице.',b='<1',test=1,orig=f'Nd60Fe30Al(10−x)Gax, x={x}')
visual={7:[2,3],8:[2,6,7,10],9:[1,2,3,4],10:[2,3,4],47:[2,3,4],48:[1,2,4,5],50:[2,3,4],56:[2,3,4,5,6,7],58:[1,2,3,4],67:[2,3],70:[1,2],71:[1,2,3,4,5],72:[1,2,3,4],85:[2,3,4,5],91:[1,2,3],107:[1,2,3,4]}
anchors={7:'3:6',8:'6:4 6:5',9:'2:4 3:1 3:9',10:'3:5',47:'2:12',48:'4:8 4:9',50:'3:2 4:37',56:'2:11 3:4 3:6',58:'4:2',67:'2:27 2:28',70:'1:21',71:'2:5 4:5 4:7',72:'3:6',85:'2:31 2:33 5:16',91:'1:20',107:'3:6'}
assert set(ids)==set(visual)==set(anchors)==set(papers)==set(r['id'] for r in obs)
assert len(set((r['id'],formula_key(r['formula']),r['geometry'])for r in obs))==len(obs)
assert len(obs)==154
obs.sort(key=lambda r:r['id'])
Pout=[];src=[];gr=[]
for i in ids:
    A=active[i]
    file=Path(f'papers-new-2/{i}.pdf')
    with pm.open(file)as z:
        count=len(z)
        st=''.join(''.join(p.get_text().split())for p in z).lower()
    assert max(visual[i])<=count and min(visual[i])>=1
    assert A['DOI'].lower()in st or (i==58 and 'bulkmetallicglassesformedbyalloying' in st) or (i==71 and 's0921-5093(00)01587-2' in st) or (i==91 and 'formationofmetal-metaltypealuminum-basedamorphousalloys'in st)
    v=','.join(map(str,sorted(visual[i])))
    Pout.append(dict(zip(['id','pages','finding','decision','visual'],[i,*papers[i],v])))
    loc=[f'p{int(p):03}-b{int(b):03}'for p,b in (x.split(':')for x in anchors[i].split())]
    sub=Path(f'round10/index/{i}/blocks.jsonl')
    if sub.exists():
        index=[json.loads(t)for t in sub.read_text('utf-8-sig').splitlines()]
        assert set(loc)<={r['id'] for r in index}
    src.append(dict(id=i,asset=file.as_posix(),sha256=hashlib.sha256(file.read_bytes()).hexdigest(),pages=count,visual=v,source=A['Статья'],doi=A['DOI'],url='https://doi.org/'+A['DOI'],match={58:'Название, Li, том, выпуск и страницы',71:'Название, авторы и PII',91:'Название, авторы и страницы'}.get(i,'DOI'),index=sub.as_posix(),text_anchors=' '.join(loc)))
    for s in sorted(set(r['system']for r in obs if r['id']==i and r['mask']=='open'and r['geometry']=='rod')):
        rows=[r for r in obs if r['id']==i and r['system']==s and r['geometry']=='rod']
        assert len(set(r['method']for r in rows))==1
        d=[r['Dmax_mm']for r in rows if r['kind']=='exact']
        unequal=sum(x!=y for x,y in itertools.combinations(d,2))
        assert len(d)<5
        gr.append(dict(id=i,system=s,rods_including_attempt=len(rows),exact=len(d),unequal_pairs=unequal,bounds=sum(bool(r['bound_mm'])for r in rows),other=sum(not r['bound_mm'] and not r['Dmax_mm']for r in rows),R8_eligible='no'))
assert sum(g['exact'] for g in gr)==7
assert {g['id']:(g['exact'],g['unequal_pairs'])for g in gr if g['exact']}=={7:(3,0),48:(3,2),56:(1,0)}
# Контроль ошибочного объединения всех индивидуальных чисел вне протоколов.
all_values=collections.defaultdict(set)
for path in ['round8/Резерв.csv','round9/w15/Ночной_резерв.csv']:
    for rr in read(path,';'):
        if rr['Система'] not in blocked|strict|ctrl and rr['Численный Dmax, мм']:
            all_values[rr['Система']].add(formula_key(rr['Состав, ат.%'].replace(',','.')))
for r in obs:
    if r['kind']=='exact' and r['mask']=='open':all_values[r['system']].add(formula_key(r['formula']))
assert max(map(len,all_values.values()))<5
assert all(len(all_values[s])==3 for s in ('Al-Fe-Gd','Nb-Ni-Sb'))
print('Even ignoring protocols: n>=3',[(s,len(v))for s,v in all_values.items()if len(v)>=3])
print('PDF pages:',sum(r['pages']for r in src),'pages visually inspected (including crops):',sum(map(len,visual.values())))
print('Rows:',len(obs),'open rod rows:',sum(g['rods_including_attempt']for g in gr),'exact:',sum(g['exact']for g in gr),'bounds:',sum(g['bounds']for g in gr))
print('Matrix #91',collections.Counter(r['kind']for r in obs if r['id']==91))
def emit(filename,rows):
    out=io.StringIO(newline='')
    wr=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter=';',lineterminator='\r\n')
    wr.writeheader()
    wr.writerows(rows)
    buf=out.getvalue().encode('utf-8-sig')
    fn=D/filename
    if '--write'in sys.argv:fn.write_bytes(buf)
    else:assert fn.read_bytes()==buf,filename
emit('papers.csv',Pout)
emit('observations.csv',obs)
emit('sources.csv',src)
emit('series.csv',gr)
cross=[]
for a in read("round9/w10/supp/extracted.csv"):
    if a['index'] not in ('3579','4436'):continue
    f=a['formula'].replace(' ','')
    if a['index']=='3579':
        found=[r for r in obs if r['id']==91 and r['formula']==f]
        if not found:continue
        target=found[0]
        assert target['kind']=='amorphous' and a['diameter']=='0.02' and not a['ref']
    else:
        found=[r for r in obs if r['id']==9 and r['geometry']=='wedge' and r['formula']==f]
        if not found or not any(a['row']==t['row'] for t in xu):continue
        target=found[0]
        assert Decimal(a['diameter'])*1000==wedges[f]
    cross.append(dict(index=a['index'],sheet=a['sheet'],row=a['row'],ref=a['ref'],formula=f,secondary_mm=a['diameter'],old_state=a['state'],id=target['id'],mask=target['mask'],primary=target['other_dimension'],locator=target['locator'],evidence=target['kind']))
assert collections.Counter(r['id']for r in cross)=={9:13,91:13},len(cross)
emit('secondary.csv',cross)
print('OK')

