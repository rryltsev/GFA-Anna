"""Create standalone Word reports from the sealed numerical tables."""
import json,sys
from pathlib import Path
import pandas as pd
from docx import Document
from docx.shared import Pt,Cm,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
out=Path(sys.argv[1])
def read(k):return pd.read_csv(out/(k+'.csv'),encoding='utf-8-sig',float_precision='round_trip')
cfg=json.loads((out/'config.json').read_text(encoding='utf8'));snap=cfg['snapshot'];r9=snap=='R9'
ink='173650';accent='086B69';gray='476071';pale='EDF4F6'
def tag(k,**a):
    z=OxmlElement('w:'+k)
    for name,v in a.items():z.set(qn('w:'+name),str(v))
    return z
def font(r,size=10.8,bold=False,color=ink):
    r.font.name='Calibri';r.font.size=Pt(size);r.bold=bold;r.font.color.rgb=RGBColor.from_string(color)
    return r
def text(st,size=10.8,bold=False,color=ink,after=6,before=0):
    p=doc.add_paragraph();p.paragraph_format.space_after=Pt(after);p.paragraph_format.space_before=Pt(before);p.paragraph_format.line_spacing=1.1
    if st:font(p.add_run(st),size,bold,color)
    return p
def title(st,new=False):
    p=doc.add_heading(st,1)
    if new:p.paragraph_format.page_break_before=True
    p.paragraph_format.space_before=Pt(0);p.paragraph_format.space_after=Pt(7)
    font(p.runs[0],21,True)
def head(st):
    p=doc.add_heading(st,2);font(p.runs[0],13.2,True,accent)
    p.paragraph_format.space_before=Pt(7);p.paragraph_format.space_after=Pt(4)
def link(p,label,url,size=10.5):
    n=OxmlElement('w:hyperlink');n.set(qn('r:id'),p.part.relate_to(url,RT.HYPERLINK,is_external=True))
    r=tag('r');pr=tag('rPr')
    for t in [tag('color',val='086C75'),tag('u',val='single'),tag('sz',val=int(size*2))]:pr.append(t)
    r.append(pr);t=tag('t');t.text=label;r.append(t);n.append(r);p._p.append(n)
def init(name):
    d=Document();sec=d.sections[0];sec.page_width=Cm(21);sec.page_height=Cm(29.7)
    sec.top_margin=Cm(1.9);sec.bottom_margin=Cm(1.75);sec.left_margin=Cm(1.9);sec.right_margin=Cm(1.9)
    sec.header_distance=Cm(.86);sec.footer_distance=Cm(.84)
    d.core_properties.title=name;d.core_properties.author='GFA Benchmark'
    n=d.styles['Normal'];n.font.name='Calibri';n.font.size=Pt(10.8);n.paragraph_format.space_after=Pt(4)
    p=sec.header.paragraphs[0];font(p.add_run('GFA     /     LIT-04          '+snap+'      •      '+name),9.4,True,accent)
    p=sec.footer.paragraphs[0];p.alignment=2;font(p.add_run('Стеклообразующая способность сплавов      /      '),9,False,gray)
    p._p.append(tag('fldSimple',instr='PAGE'));return d
def table(h,rows,widths,left=1,sz=10):
    t=doc.add_table(rows=0,cols=len(h));t.autofit=False;t.alignment=WD_TABLE_ALIGNMENT.CENTER
    for c,w in zip(t.columns,widths):c.width=Cm(w)
    mm=tag('tblCellMar')
    for k,v0 in [('top',56),('bottom',56),('left',77),('right',77)]:mm.append(tag(k,w=v0,type='dxa'))
    t._tbl.tblPr.append(mm)
    for i,row in enumerate([h]+rows):
        tr=t.add_row();pr=tr._tr.get_or_add_trPr();pr.append(tag('cantSplit'))
        if i==0:pr.append(tag('tblHeader'))
        for j,(c,v0) in enumerate(zip(tr.cells,row)):
            c.width=Cm(widths[j]);c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            c._tc.get_or_add_tcPr().append(tag('shd',fill=ink if not i else pale if i%2 else 'F8FAFB'))
            p=c.paragraphs[0];p.alignment=0 if j<left else 2;p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1.0
            font(p.add_run(str(v0)),sz,not i or (j==0 and left>1),'FFFFFF' if i==0 else ink)
def n(x,p=3):
    if pd.isna(x):return '—'
    return f'{x:.{p}f}'.replace('.',',').replace('-','−')
def pc(x):return n(x*100,2)
def fig(fn,w=16.95):
    p=doc.add_paragraph();p.alignment=1;p.paragraph_format.space_after=Pt(3)
    p.add_run().add_picture(str(out/fn),width=Cm(w))
def caption(st):
    text(st,9.7,False,gray,6,3)
def note(st):
    text(st,10.8,True,accent,6,4)
def rline(k):
    r=v.loc[k];return [k,int(r.points),pc(r.C),pc(r.hit2),n(r.mae),n(r.regret2)]
def integer(x):return f'{int(x):,}'.replace(',',' ')
doc=init('Ward и соавторы, 2018')
d=read('labels');s=read('summary')
v=s.query("variant=='strict'").set_index('model_id');b=s.query("variant=='blocked'").set_index('model_id')
m=v.loc['D05_Ward'];h=v.loc['H']
cl=read('classifier');raw=read('predictions');g=raw.query("variant=='strict' and model_id=='D05_Ward'")
pool=json.loads((out/'pool/checks.json').read_text(encoding='utf8'))
fits=read('training').query("model_id=='D05_Ward'")
a=read('ward_paired').query("variant=='strict' and other=='H' and unit=='system'").set_index('metric')
def interval(r,scale=1,digits=3):
    return f'[{n(r.lo*scale,digits)} до {n(r.hi*scale,digits)}]'
title('Как Ward предсказывает критический диаметр')
note(f'{snap}    /    {len(d)} составов    •    {int(m.systems)} систем    •    {int(m.sources)} источников    •    {int(m.pairs)} пар')
if r9:
    text('По средней ошибке диаметра Ward и H практически совпали. Ward чаще находил максимум за две плавки, H чаще правильно упорядочивал пары составов. На девяти системах ни одно из этих различий не даёт уверенного преимущества.',11.6)
else:
    text(f'Ошибка Ward составила {n(m.mae)} мм, у H — {n(h.mae)} мм. Прогнозы по строкам и разбиения по системам прилагаются. Сравнение доверительных интервалов требует учёта общих первоисточников.')
head('Основной эксперимент с исключением системы и источника')
table(['Метод','Точек','C, %','Hit@2, %','MAE, мм','Потеря, мм'],[rline(k) for k in ['D05_Ward','H','M10_RF','RF','Z22_CNN','Z23_DNN','M11_XGB','M05_RQGPR','PHS_Gallego_gate','negP','Random','H15']],[4.12,1.93,2.19,2.69,2.88,3.25],1,10.2)
caption('C — доля верно упорядоченных пар с разными диаметрами. Равные баллы дают пол-очка. Hit@2 — вероятность выбрать хотя бы один максимум за две плавки с учётом ничьих. Потеря — разница между максимумом и лучшим из двух выбранных диаметров. MAE — средний модуль ошибки. Каждая система имеет одинаковый вес.')
head('Парная проверка Ward против H')
table(['Показатель','Разность','95%-й интервал'],[
['Верные пары, п. п.',n(100*a.loc['C'].effect,2),interval(a.loc['C'],100,2)],
['Попадание в максимум, п. п.',n(100*a.loc['hit2'].effect,2),interval(a.loc['hit2'],100,2)],
['Сокращение MAE, мм',n(a.loc['mae'].effect,4),interval(a.loc['mae'],1,4)],
['Сокращение потери, мм',n(a.loc['regret2'].effect),interval(a.loc['regret2'])]],[7.55,3.2,6.32],1,10.2)
caption('Положительная разность означает преимущество Ward. Даны парные бутстреп-интервалы по системам для отдельных сравнений. Разбиение по первоисточникам и поправка Холма для знаковых тестов приведены в ward_paired.csv.')
if r9:
    text('У H15 подтверждено сечение только для B–Co–W. Его 17 точек показаны справочно. Минимальную MAE на всей панели дал M10_RF. Проверка ретроспективная, поэтому выбор лучшего результата на R9 требует проверки на новых сериях.',10.6)
title('Как отделено обучение от проверки',True)
p=text('')
link(p,'Ward и соавторы, Acta Materialia, 2018','https://doi.org/10.1016/j.actamat.2018.08.002')
font(p.add_run('     /     '),10,False,gray)
link(p,'Архив Materials Data Facility','https://acdc.alcf.anl.gov/mdf/detail/pub_14_ward_machine_v1.2/')
text('Воспроизведена двухступенчатая схема Ward. Это адаптация для переноса между системами. Условные диаметры 0 и 0,2 мм из исходной базы лент и кристаллических сплавов исключены из регрессии. Сохранённые веса Ward не использовались.')
head('1. Независимый классификатор')
text(f'Из {integer(pool["raw"])} записей отобрано {integer(pool["kept"])} уникальных составов. До обучения исключены все системы, их надсистемы, источники и совпадающие составы из обеих панелей регрессии, включая обучающие строки. Поэтому для каждой строки регрессии признаки классификатора получены извне.')
counts=pool['classes']
table(['Класс','Строк','Содержание'],[['BMG',integer(counts['BMG']),'Объёмные металлические стёкла'],['Ribbon',integer(counts['Ribbon']),'Аморфные ленты'],['None',integer(counts['None']),'Кристаллические образцы']],[3.1,2.5,11.5],3,10.2)
text('WEKA 3.7.13 обучает лес из 110 деревьев. В каждом узле рассматриваются 12 признаков из 201. К 209 расчётным признакам регрессии добавлены предсказанный класс и три доли голосов. Это оценки принадлежности к классу. Они не измеряют вероятность D ≥ 5 мм.',10.6,False,ink,4,6)
head('2. Регрессия диаметра')
f=fits[fits.variant=='strict']
text(f'В каждом из {len(f)} внешних разбиений остались от {int(f.n_train.min())} до {int(f.n_train.max())} измерений. Правила допуска и идентификаторы те же, что для контрольного RF. AdditiveRegression последовательно обучает шесть лесов по 80 деревьев, по семь признаков на узел, шаг 1. Прогнозы в миллиметрах усредняются по состояниям 20261228–20261230 до расчёта рангов.')
text('Проверка blocked полностью исключает внешнюю панель. Один набор моделей обучен на отдельной выборке. Результаты этого эксперимента даны на с. 4.')
head('Проверка исходных данных')
text('В присланном oqmd_hull.txt прочитано 22 930 строк. После обработки повторов и добавления чистых элементов все 22 869 активных фаз совпали с ранее извлечённой базой. Все 2 864 файла классов WEKA в Magpie.jar побайтно совпали с используемой библиотекой. Присланный JAR проверен без запуска.')
if r9:
    note('До фильтрации в архиве Ward были 30 разных составов R9. Для Ho₅₅Al₂₅Co₂₀ у Ward указано 3 мм, в R9 сохранено 5 мм. Все совпадения исключены из обучения классификатора.')
title('В каких системах ошибается модель',True)
fig('systems.png')
caption('Верхняя диаграмма сопоставляет четыре метода. Для C лучшее значение справа, для ошибки — слева. Пунктир на отметке 50 % показывает ожидаемый результат случайного порядка.')
fig('diameters.png')
caption('По горизонтали отложен измеренный диаметр, по вертикали — прогноз на отложенном составе. Ромбы соответствуют наблюдениям от 5 мм. На диагонали прогноз и измерение равны. Совпадающие точки могут накладываться.')
if r9:
    note('Для девяти составов с D ≥ 5 мм все три метода дали прогноз ниже порога. Максимальный прогноз Ward составил 3,04 мм при измеренном максимуме 10 мм на панели.')
    text('В Ce–Cu–Ga модель выбрала Ce70Ga15Cu15 и Ce70Ga13Cu17. Лучший из этих двух составов уступил максимуму серии на 7 мм. В Al–Co–Ho и Ca–Mg–Pd Ward нашёл единственных лидеров. На четырёх сериях с единственным максимумом результат Ward равен 2 из 4, H — 0 из 4.')
else:
    text(f'У Ward диапазон прогнозов от {n(g.score.min())} до {n(g.score.max())} мм. Системы и отдельные ошибки приведены на листах «Системы» и «Прогнозы».')
title('Что добавляет классификатор GFA',True)
bal=read('balanced/summary').set_index(['variant','model_id'])
count=read('balanced/class_counts')
cb=count[(count.scheme=='balanced')&(count.seed=='mean')].iloc[0]
note(f'В основной проверке классификатор назвал объёмным стеклом {int((cl.gfa=="BMG").sum())} из {len(cl)} образцов. При равных размерах классов — {int(cb.BMG)} из {len(cl)}.')
text('В проверке все образцы относятся к объёмным стёклам. Здесь можно оценить полноту распознавания этого класса. Для оценки специфичности и точности трёхклассовой классификации нужна независимая выборка с лентами и кристаллическими образцами.')
if r9:
    text('В основной выборке только 1,91 % BMG. Среди них 25 тройных составов. И ленты, и кристаллические сплавы взяты из одного справочника. Источник и число элементов могут влиять на ответ. Все 120 прогнозов класса совпали с Ribbon. Различаются только вероятности.')
head('Влияние четырёх дополнительных признаков')
def row(name,z):return [name,pc(z.C),pc(z.hit2),n(z.mae),n(z.regret2)]
def variants(var,q):
    return [row('Ward, среднее трёх',q.loc['D05_Ward']),row('Без GFA',q.loc['D05_plain']),row('Ward, состояние 1',q.loc['D05_fixed']),row('Равные классы',bal.loc[(var,'D05_balanced')]),row('Только P(BMG)',q.loc['D05_GFA']),row('H',q.loc['H'])]
cols=['Метод','C, %','Hit@2, %','MAE, мм','Потеря, мм']
width=[5.83,2.33,2.69,2.84,3.37]
table(cols,variants('strict',v),width,1,10.1)
caption('Первая строка — основной результат. Во второй сохранены 209 признаков, но удалены класс и три вероятности. Третья строка повторяет опубликованное начальное состояние леса на новых разбиениях.')
text(f'После обнаружения дисбаланса выполнена дополнительная проверка. Из каждого класса случайно отобрано по {int(cb.rows/3)} записей без возвращения на каждое состояние. Это меняет и частоты классов, и размер обучающей выборки. В основной рейтинг результат не включён.')
head('Вся панель исключена из обучения диаметра')
table(cols,variants('blocked',b),width,1,10.1)
if r9:
    text('Обучение на 41 внешней точке увеличивает MAE Ward до 2,612 мм. Для H с калибровкой на той же выборке получено 1,809 мм. У модели без GFA в основном режиме ошибка меньше на 0,030 мм, но доля верных пар ниже на 4,19 п. п. Стабильного выигрыша от добавления класса не видно.',10.5,False,ink,5,6)
title('Площадь поиска и стоимость отбора',True)
if (out/'localization.png').exists():
    fig('localization.png',16.35)
    caption('Зелёным выделены 20 % площади с лучшим баллом. Ромбы — измерения от 5 мм, кружки — остальные измерения. Охват показывает долю удачных составов, попавших в выделенную область. Для равных баллов на границе используется доля принятия.')
if r9:
    text('Только в Al–Co–Ho и Ce–Cu–Ga есть диаметры от 5 мм. На всех трёх сетках Ward пропустил все девять таких точек. H охватил все четыре в Al–Co–Ho вместе с остальными 13 измерениями этой системы. В Ce–Cu–Ga H пропустил все пять.')
head('Две плавки после предварительного отбора')
u=read('funnel_summary');u=u[(u.second=='D05_Ward')&(u.q==.2)].set_index('filter')
table(['Первый этап','Hit@2, %','Лучший D, мм','Потеря, мм'],[[lab,pc(u.loc[k].hit2),n(u.loc[k].best2_mm),n(u.loc[k].regret2_mm)]for k,lab in [('H','H'),('Random','Случайный выбор'),('D05_GFA','Вероятность BMG')]], [5.6,3.5,4.1,3.85],1,10.1)
caption('На первом этапе остаются верхние 20 % списка с округлением вверх, минимум два состава. Второй этап выбирает два по прогнозу Ward. Этот бюджет задан долей списка измерений и отличается от доли площади на рисунке.')
if r9:
    text('Без предварительного отбора Ward даёт Hit@2 = 44,44 %. После фильтра H частота попадания падает до 30,63 %, а средняя потеря снижается с 1,278 до 0,983 мм. На этой панели случайный фильтр показывает 37,13 % и 0,947 мм. Данных для рекомендации связки H и Ward недостаточно.')
title('Надёжность сравнения и повторение',True)
head('Чувствительность к составу панели')
st=read('sensitivity').query("variant=='strict'")
rows=[]
for k,label in [('all','Вся панель'),('nonpacking','Без отбора по упаковке'),('no_ward_raw_exact','Без совпадений с Ward'),('no_ward_raw_or_superset','Также без надсистем'),('unique_leader','Единственный лидер')]:
    z=st[st.subset==k].set_index('model_id')
    if z.empty:continue
    x=z.loc['D05_Ward'];y=z.loc['H']
    rows.append([label,x.systems,pc(x.C),pc(y.C),pc(x.hit2),pc(y.hit2)])
table(['Серии','Систем','C Ward, %','C H, %','Hit Ward, %','Hit H, %'],rows,[5.33,1.83,2.46,2.02,2.88,2.53],1,9.8)
caption('Hit обозначает Hit@2. Сравнение подмножеств выполнено при фиксированных прогнозах. Из основного обучения все выявленные пересечения уже исключены.')
if r9:
    text('После исключения всех систем с точными совпадениями в исходном архиве остаются пять систем. Hit@2 Ward снижается до 20 %. Если дать равный вес каждому из семи источников, разность Hit@2 Ward и H на всей панели составит всего +0,48 п. п. с интервалом от −42,38 до +42,86 п. п.')
head('Какие проверки пройдены')
checks=json.loads((out/'environment/leakage.json').read_text(encoding='utf8'))
maps=read('map_checks')
text(f'В {checks["folds"]} разбиениях заменены проверочные диаметры и переставлены строки. При повторе с состоянием 20261228 прогнозы и файлы деревьев совпали. Фильтр отклонил все {checks["excluded_challenges"]} специально добавленные записи. Проверены шесть перестановок элементов. Проверка происхождения опирается на доступные ссылки и сведения о составе сплавов. Не все первичные таблицы удалось проверить построчно.')
text(f'Построено {len(maps)} сеток, суммарно {integer(maps.cells.sum())} точек для каждого варианта. На измеренных составах численный расчёт по сохранённым деревьям совпал с прямым вызовом WEKA. В книге приведены индивидуальные результаты и интервалы. Подробности проверки хранятся в environment.')
if (out/'environment/repeat.json').exists():
    repeat=json.loads((out/'environment/repeat.json').read_text(encoding='utf8'))
    note(f'При повторном обучении совпали численные таблицы ({len(repeat["tables"])}), файлы моделей ({repeat["forests"]}) и прогнозы на всех сетках ({repeat["maps"]}) для четырёх вариантов.')
if r9 and (out/'environment/extension_test.json').exists():
    text('Для технического теста к проверке временно добавлены 15 имеющихся точек B–Co–Mo. Эти точки удалены из прежнего обучения. Повтор на 10 системах подтверждает работу кода при расширении. В научные результаты тест не входит.',10)
head('Какие данные нужны дальше')
text('В первую очередь нужны независимые серии с единственным максимумом и диаметрами по обе стороны от 5 мм. Для проверки классификатора нужны измерения разных классов из независимых источников. Команда expand из README.md последовательно повторяет все четыре стадии на новой конфигурации.')
caption('Исходные результаты H и H15 сохранены. Числа статьи и архивные проверки вынесены на лист «Архив Ward». Текущие оценки относятся к переобученным моделям.')
doc.save(out/'GFA_LIT04_report.docx')
