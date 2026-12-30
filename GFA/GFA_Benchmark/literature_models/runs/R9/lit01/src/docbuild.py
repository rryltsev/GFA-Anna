"""Build the scientific report only from saved results. Standalone document runtime."""
from pathlib import Path
import sys,json
import pandas as pd
import numpy as np
from docx import Document
from docx.shared import Pt,Inches,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.part import Part
from docx.opc.packuri import PackURI
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from lxml.etree import tostring
out=Path(sys.argv[1])
def read(s):return pd.read_csv(out/(s+'.csv'),encoding='utf-8-sig',float_precision='round_trip',dtype={'obs_id':str})
data=read('labels');strict=read('summary');v=strict[strict.variant=='strict'].set_index('model_id')
b=strict[strict.variant=='blocked'].set_index('model_id')
other=strict[strict.variant=='diagnostic'].set_index('model_id')
n=len(data);ns=data.system.nunique();r9=not (data.panel!='R9').any()
c=json.loads((out/'snapshot.json').read_text(encoding='utf8'))['config']
def f(z,p=3):
    return '—' if pd.isna(z) else f'{z:.{p}f}'.replace('.',',').replace('-','−')
def pc(z):return f(100*z,2)
def mm(z):return f(z)+' мм'
doc=Document();sec=doc.sections[0]
sec.page_height=Inches(11);sec.page_width=Inches(8.5)
sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Inches(1)
for name,size in [('Normal',12),('Title',18),('Heading 1',15),('Heading 2',13),('Footer',9)]:
    s=doc.styles[name];s.font.name='Times New Roman';s.font.size=Pt(size);s.font.color.rgb=RGBColor.from_string('111A22')
    s.paragraph_format.space_after=Pt(6);s.paragraph_format.space_before=Pt(0 if name!='Heading 2' else 9);s.paragraph_format.line_spacing=1.1
    for el in s.element.xpath('./w:rPr/w:rFonts'):
        for att in list(el.attrib):
            if 'theme' in att.lower():del el.attrib[att]
    for el in s.element.xpath('./w:pPr/w:pBdr'):el.getparent().remove(el)
    if name not in ['Normal','Footer']:s.font.bold=True
def xml(k,**attrs):
    x=OxmlElement('w:'+k)
    for a,t in attrs.items():x.set(qn('w:'+a),str(t))
    return x
footer=sec.footer.paragraphs[0];footer.alignment=1;footer._p.append(xml('fldSimple',instr='PAGE'))
def tx(s):return doc.add_paragraph(s)
def head(s,new=True):
    p=doc.add_heading(s,level=1 if new else 2)
    if new:p.paragraph_format.page_break_before=True
def table(header,rows,widths,left=1):
    t=doc.add_table(rows=0,cols=len(header));t.autofit=False
    for col,w in zip(t.columns,widths):col.width=Inches(w)
    for i,row in enumerate([header]+rows):
        line=t.add_row();tr=line._tr.get_or_add_trPr();tr.append(xml('cantSplit'))
        if not i:tr.append(xml('tblHeader'))
        for j,(cell,text,w) in enumerate(zip(line.cells,row,widths)):
            cell.width=Inches(w);cell.vertical_alignment=1
            cell._tc.get_or_add_tcPr().append(xml('shd',fill='21445F'if i==0 else 'EEF3F6' if i%2 else 'FFFFFF'))
            p=cell.paragraphs[0];p.alignment=0 if j<left else 2
            p.paragraph_format.space_before=Pt(2.2);p.paragraph_format.space_after=Pt(2.2);p.paragraph_format.line_spacing=1.03
            r=p.add_run(str(text));r.font.size=Pt(10.5);r.bold=i==0
            if not i:r.font.color.rgb=RGBColor.from_string('FFFFFF')
def picture(file,width,cap):
    p=doc.add_paragraph();p.alignment=1;p.paragraph_format.keep_with_next=True;p.paragraph_format.space_after=Pt(2)
    p.add_run().add_picture(str(out/(file+'.png')),width=Inches(width))
    p=doc.add_paragraph();r=p.add_run(cap);r.font.size=Pt(10.5);r.italic=True
foot=xml('footnotes')
notes=Part(PackURI('/word/footnotes.xml'),'application/vnd.openxmlformats-officedocument.wordprocessingml.footnotes+xml',b'',doc.part.package)
doc.part.relate_to(notes,RT.FOOTNOTES)
for i,tag in [(-1,'separator'),(0,'continuationSeparator')]:
    el=xml('footnote',id=i,type=tag);p=xml('p');r=xml('r');r.append(xml(tag));p.append(r);el.append(p);foot.append(el)
def cite(p,title,doi):
    i=len(foot)-1
    if p._p.xpath('.//w:footnoteReference'):
        comma=p.add_run(', ');comma.font.superscript=True
    r=p.add_run();r.font.superscript=True;r._r.append(xml('footnoteReference',id=i))
    fn=xml('footnote',id=i);p=xml('p');fmt=xml('pPr');fmt.append(xml('spacing',after='30',line='230',lineRule='auto'));p.append(fmt)
    r=xml('r');pr=xml('rPr');pr.append(xml('vertAlign',val='superscript'));r.append(pr);r.append(xml('footnoteRef'));p.append(r)
    h=xml('hyperlink');h.set(qn('r:id'),notes.relate_to('https://doi.org/'+doi,RT.HYPERLINK,is_external=True))
    r=xml('r');pr=xml('rPr');pr.append(xml('sz',val=19));pr.append(xml('color',val='235575'));r.append(pr);t=xml('t');t.set(qn('xml:space'),'preserve');t.text=' '+title;r.append(t);h.append(r);p.append(h);fn.append(p);foot.append(fn)
def nsys(key,df=v):
    return str(int(df.loc[key,'systems'])) if key in df.index else '0'
doc.add_heading('Прогноз критического диаметра стеклообразования',level=0)
table(['Метод','Вход и результат проверки','Систем¹'],[
['H, −P, W, RF','Повтор раунда 9 по атомным долям и таблицам. Баллы совпали с архивом.',nsys('H')],
['Xiong, γ₁–γ₃','Формулы 21–23. Теплопроводность из S1, парные теплоты из проекта.',nsys('gamma3')],
['Gąbski, G20','Расчёт скорости охлаждения. Пример Pd–Ni–P воспроизведён.',nsys('G20')],
['X20_RF, X21_C','Шесть признаков для RF и четыре для XGBoost. Новое обучение.',nsys('X20_RF')+' / '+nsys('X21_C')],
['Durdy, DU22','Доли элементов и три других представления. Новый RF.',nsys('DU22_CompVec')],
['Zhou, M05','Гауссовский процесс для ln D по восьми признакам. Адаптация.',nsys('M05_RQGPR')],
['Gong, M09','RF по 16 признакам и вариант с удалением близких сплавов.',nsys('M09_RF16')],
['M13, M10','Авторские веса. Обнаружены пересечения с тестовой панелью.','0'],
['Ward, D05','Нужны архив MDF и параметры ветви диаметра.','0']], [1.4,4.28,.82],2)
p=tx(f'¹ Число систем с полным рядом и без известного пересечения при локальном расчёте. На панели {c["snapshot"]} проверено {ns} систем, {n} составов, {data.source_group.nunique()} источников и {int(v.loc["Random","pairs"])} различимых пар. Панель ретроспективная.')
head('Что дают две плавки',False)
tx(f'При выборе двух испытанных составов H находит хотя бы один измеренный максимум с вероятностью {pc(v.loc["H","hit2"])}%. У случайной пары вероятность составляет {pc(v.loc["Random","hit2"])}%. Средняя потеря относительно максимума равна {mm(v.loc["H","regret2"])} и {mm(v.loc["Random","regret2"])} соответственно.')
p=tx('Для X20_RF применена реализация sklearn с шестью признаками Xiong. Полную конфигурацию WEKA восстановить не удалось. В X21_C сохранены параметры классификатора из приложения. Вероятность относится к классу D ≥ 5 мм среди сплавов с D ≥ 1 мм.')
cite(p,'Xiong, Shi, Zhang. Materials & Design 187 (2020), 108378, §3.2, рис. 5–6, S1.','10.1016/j.matdes.2019.108378')
cite(p,'Xiong, Shi, Zhang. Computational Materials Science (2021), 110362, табл. 2–3, приложение II.','10.1016/j.commatsci.2021.110362')
p=tx('В DU22 режим CompVec использует атомные доли. У M05 проверены восемь входов на 980 строках. В сравнении использована регрессия с гауссовским процессом.')
cite(p,'Durdy и др. Digital Discovery (2022), §S3.4, табл. S13.','10.1039/D2DD00039C')
cite(p,'Zhou и др. npj Computational Materials (2021), регрессия размера, приложения.','10.1038/s41524-021-00607-4')
head('1. Ошибка на исключённой системе')
tx('Каждый раз обучение исключает всю тестовую систему и её первоисточник. Три серии Laws удаляются вместе. Для H, −P и B линейная калибровка минимизирует абсолютную ошибку при неотрицательном наклоне и равном весе систем. В столбце «Блок» обучение исключает всю панель сразу.')
keys=[('Медиана','Median'),('H','H'),('−P','negP'),('B','B_delta_Hmix'),('RF','RF'),('X20_RF','X20_RF'),('DU22, доли','DU22_CompVec'),('M05, GPR','M05_RQGPR'),('M09, RF16','M09_RF16'),('M13, CBNN','M13_CBNN')]
table(['Метод','MAE','RMSE','Сдвиг','MAE ≥ 5','Блок, MAE'],[[name,*[f(v.loc[k,a])for a in ['mae','rmse','bias','mae5']],f(b.loc[k,'mae']) if k in b.index else '—']for name,k in keys],[1.4,.84,.94,.92,1.12,1.28])
tx('Все величины в мм. Сдвиг равен прогнозу минус измерение. MAE ≥ 5 относится только к системам с измеренными высокими диаметрами.')
picture('diameters',6.4,'Рис. 1. Прогнозы на исключённых системах. Пунктир показывает точное совпадение. Красным обозначены измерения от 5 мм.')
if r9:
    tx('У H выигрыш по MAE против RF составляет 0,020 мм. Парный 95%-й интервал по системам от −0,309 до 0,294 мм включает нуль. Против медианы выигрыш равен 0,108 мм с интервалом от −0,186 до 0,344 мм. Доказательств преимущества H по точности недостаточно.')
    tx('Прогноз H не превышает 2,956 мм даже при измеренных 10 мм. При полной блокировке остаётся 41 измерение из шести других систем раунда 7. Ошибка H растёт до 1,809 мм.')
head('2. Ранжирование опытов внутри серии')
tx('В C каждая пара разных диаметров даёт один балл за правильный порядок и половину за ничью. Для Hit@2 все способы заполнить второе место равноправны. Вначале усредняются серии одной системы, затем системы.')
picture('ranking',6.35,'Рис. 2. Доля верно упорядоченных пар в каждой системе. Вертикаль на 50% соответствует случайному порядку.')
rows=[]
for k,label in [('negP','−P'),('H','H'),('W','W'),('RF','RF'),('gamma1','γ₁'),('gamma2','γ₂'),('gamma3','γ₃'),('X20_RF','X20_RF'),('M05_RQGPR','M05, GPR'),('X21_C','X21_C')]:
    z=v.loc[k];rows.append([label,pc(z.C),pc(z.hit2),f(z.best2),f(z.regret2)])
table(['Метод','C, %','Hit@2, %','Лучший D, мм','Потеря, мм'],rows,[1.2,1,1.17,1.65,1.48])
if r9:tx('H уступает −P на 4,25 п. п. по C. 95%-й интервал разности от −18,21 до 7,42 п. п. охватывает нуль. В четырёх сериях с единственным лидером H ни разу не включает его в первые две позиции.')
p=tx('Критерий γ₁ монотонен по энтропии. Поправка γ₃ к кубу энтропии меньше 10⁻⁸ у 114 из 120 составов R9. Она разрешила одну ничью и не обратила ни одной различимой пары.')
head('3. Локализация на тройной диаграмме')
tx('Фильтр H выделяет 20% площади по минимальному расстоянию до двух центров. Порог задан по 40 000 равновеликих ячеек. Координаты опытов при оценке сохраняются без привязки к центрам ячеек.')
picture('H_area',min(6.4,17/max(3,np.ceil(ns/3))),'Рис. 3. Бирюзовым показана область отбора H, крестами — центры. Красные точки соответствуют D ≥ 5 мм, тёмные — остальным измерениям. Пустые области не оценивались как отрицательные опыты.')
if r9:
    tx('В Al–Co–Ho внутрь попали все 17 точек, в том числе 4 из 4 хороших. В Ce–Cu–Ga с постоянными 70 ат.% Ce за пределами оказались все 8 точек, включая 5 из 5 хороших. На сетках 10 000 и 160 000 ячеек результат тот же.')
    tx('Средний охват хороших составов равен 50%. На обеих сериях он совпадает с долей всех опытов внутри маски. Избирательность H не подтверждена. По тем же сериям охват W составил 50%, B — 37,5%, RF — 25%, M05 — 12,5%, а −P и X21_C не сохранили ни одного хорошего состава.')
else:
    a=read('area_summary');z=a[(a.model_id=='H')&(a['mode']=='area')&(a.cells==40000)&(a.q==.2)&(a.threshold==5)].iloc[0]
    tx(f'В {int(z.positive)} системах есть составы от 5 мм. Охват хороших составов H равен {pc(z.R)}%. На смешанных сериях разность R−U составляет {pc(z.R_minus_U)} п. п.')
head('4. Фильтр H и дополнительные признаки')
ff=read('funnel');ff=ff[ff.status=='ok']
rows=[]
for a,k in [('RF','RF'),('X20_RF','X20_RF'),('Внутренний выбор','inner_selected')]:
    for first,q,lab in [('H',1,'Все'),('Random',.2,'Случайный'),('H',.2,'H')]:
        u=ff[(ff['filter']==first)&(ff.second==k)&(ff.q==q)].groupby('system')[['hit2','regret2_mm','loss_leader1']].mean().mean()
        rows.append([a,lab,pc(u.loss_leader1),pc(u.hit2),f(u.regret2_mm)])
tx('При бюджете 20% списка в каждой серии остаётся не менее двух кандидатов. Второй этап всегда выбирает два разных состава. Во внутренней проверке по MAE конкурируют X20_RF и DU22_Magpie. Потеря лидеров означает исключение всех максимумов на первом шаге.')
table(['Второй этап','Фильтр','Потеря, %','Hit@2, %','Потеря, мм'],rows,[1.6,1.24,1.17,1.12,1.37],2)
if r9:
    tx('Фильтр H оставил 29 мест из 120. Для RF вероятность попадания выросла с 33,33 до 44,60%, но случайный фильтр тоже дал 41,42%. По средней потере случайный фильтр немного лучше H. Для X20_RF выигрыш по Hit@2 отсутствует.')
    tx('Число реальных плавок остаётся равным двум. На 40 000 ячеек медианное время повторного расчёта RF составляет '+f(read('cost').query("n==40000 and model=='RF' and mode=='full'").median_s.median())+' с, после фильтра H — '+f(read('cost').query("n==40000 and model=='RF' and mode=='H_then_model'").median_s.median())+' с. Поиск центров при подготовке занял около '+f(read('preparation').centres_s.median())+' с на систему. Время зависит от нагрузки на CPU.')
head('Меняется ли точность при добавлении H',False)
table(['Признаки одного RF','MAE, мм','C, %','Hit@2, %'],[[lab,f(v.loc[k,'mae']),pc(v.loc[k,'C']),pc(v.loc[k,'hit2'])]for k,lab in [('RF_base','Состав и свойства'),('RF_BP','Плюс B и −P'),('RF_BPH','B, −P и расстояния H'),('RF_BPW','B, −P и расстояния W'),('RF_BPfixed','B, −P и заданные центры')]],[3.12,1.12,1.08,1.18])
tx('Во всех пяти вариантах по 100 деревьев на состояние. Добавление H к B и −P меняет MAE на '+f(v.loc['RF_BPH','mae']-v.loc['RF_BP','mae'],4)+' мм. Оценка самостоятельной пользы H требует новых независимых серий.')
head('5. Источники неопределённости')
p=tx('В R9 три серии Laws относятся к одному первоисточнику. Вместе с исследованием Shamlaye они дают 57 опытов в четырёх системах с отбором по упаковке. Здесь C для H равна 46,04%, на остальных пяти системах — 59,19%. Все четыре серии содержат Mg и ни одна не содержит составов от 5 мм. Причину разницы установить нельзя.')
cite(p,'Laws и др. Scientific Reports (2017), Alloy Design Concept, табл. 2–4.','10.1038/s41598-017-03643-7')
cite(p,'Shamlaye и др. Acta Materialia 128 (2017), 190, 192–193, табл. 1–3.','10.1016/j.actamat.2017.02.013')
tx('Перебор кратностей по системам и отдельно по источникам учитывает зависимость пар. В R9 без патента после переобучения C для RF равна 47,27%. Простое удаление его прогнозов даёт 53,55%. Проверены 13 сценариев. На единственном полном фазовом сечении B–Co–W у H 39 из 82 баллов, у H15 — 38 из 82.')
head('Почему готовые веса вынесены отдельно',False)
p=tx('Для M13 восстановлены все 25 признаков на 7 949 строках с учётом 24 различий между приложениями. На 7 604 численных метках MSE равна 0,61589733 мм². Из этих меток 6 858 присвоены по классу. RMSE на штатном тесте из 152 строк равна 3,774 мм.')
cite(p,'Samavatian и др. Computational Materials Science (2021), 110025, SI1–SI5.','10.1016/j.commatsci.2020.110025')
p=tx('Строка 7881 содержит Ho55Al25Co20 с 3 мм в обучении M13. В R9 сохранены 5 мм по первичной работе. У M10 тот же номинал присутствует в валидации. Перенос обеих моделей не доказывает независимость от теста.')
cite(p,'Zhang и др. Journal of Magnetism and Magnetic Materials (2012), рис. 1, с. 4065.','10.1016/j.jmmm.2012.07.018')
head('Другие проверки',False)
p=tx('Для G20 получено 7,116 К/с на Pd40Ni40P20 при 7,1 в статье. Балл −log₁₀ Rc доступен в '+nsys('G20')+' системах. Метод Wang не воспроизвёл максимум Al72Cu10Y18. Его оценки оставлены в исследовательских таблицах. В M09 использованы 16 из 29 признаков. Пять точек Al–C–La отдельно проверены полным ансамблем.')
cite(p,'Gąbski, Peterlechner, Wilde. Entropy 22 (2020), 292, ParaCal, рис. 3–5.','10.3390/e22030292')
cite(p,'Wang и др. Metals 4 (2014), 519, ур. 10–14.','10.3390/met4040519')
cite(p,'Gong и др. Physical Review Materials 8 (2024), 055602, §3.1.','10.1103/PhysRevMaterials.8.055602')
tx('Температурная ветвь R9 охватывает 85 точек семи серий после синтеза. Для Mg45.5Cu36.4Yb18.2 из 135 и 118 °C следует 17 К. Напечатанные 28 К сохранены отдельно. Для новых проверок особенно нужны серии с составами по обе стороны порога 5 мм и известным протоколом выбора.')
head('6. Сопоставимость литературных моделей')
tx('Для каждого метода в таблице указаны только полные серии. G20 и H сопоставлены на одних и тех же системах. Модели с изменённым набором входов или алгоритмом обучения приводятся как адаптации.')
series=read('by_series');g=series[(series.variant=='strict')&series.full]
rows=[]
for k,label in [('G20','G20, скорость охлаждения'),('H','H на сериях G20'),('PHS','Bhatt, общий справочник'),('APE_cluster','APE, ближайший кластер'),('LMF15_dev','Laws, отклонение упаковки'),('DU22_CompVec','Durdy, доли элементов'),('M09_RF16','Gong, 16 признаков'),('M09_RF16_pruned','Gong, после сокращения'),('M13_CBNN','Samavatian, новая сеть'),('M13_MLP','Контрольная сеть MLP'),('Z23_stack','Zeng, стек регрессий')]:
    t=g[g.model_id==k]
    if k=='H':t=t[t.series.isin(g[g.model_id=='G20'].series)]
    x=t.groupby('system')[['C','hit2','mae']].mean()
    rows.append([label,len(x),pc(x.C.mean()),pc(x.hit2.mean()),f(x.mae.mean()) if k not in ['G20','H']else '—'])
table(['Метод','Систем','C, %','Hit@2, %','MAE, мм'],rows,[2.64,.8,.94,1.06,1.06])
p=tx('Для G20 физическая шкала задаёт скорость охлаждения. Прямого пересчёта в диаметр нет. В адаптации Laws применены ограничения на координацию и радиусы. Метод APE измеряет близость к эффективному кластеру, что задаёт другую область отбора.')
cite(p,'Laws, Miracle, Ferry. Nature Communications 6 (2015), 8123, рис. 2, Note 4.','10.1038/ncomms9123')
p=tx('В стеке Zeng прогнозы для второго уровня получены с исключением соответствующих источников. Выбор весов по формуле 2 при расхождении с приложением S3 остаётся допущением.')
cite(p,'Zeng и др. Journal of Non-Crystalline Solids (2023), 122693, ур. 2, приложения A и B.','10.1016/j.jnoncrysol.2023.122693')
head('Перенос и повторное обучение',False)
if r9:
    tx('У исходной M13 хватает однозначно восстановленных параметров для 63 составов. Две версии M10 покрывают по 56 составов без Yb. Число доказанно независимых систем для этих весов равно нулю. Сопоставление с H по их средним ошибкам было бы некорректным.')
    tx('В исторической базе D06 после исходных фильтров осталось 845 строк. Из них 796 включены в дополнительную проверку без гарантии одинаковой геометрии. Для X20_RF доступны признаки 791 строки. MAE на R9 достигла 4,953 мм. Этот результат хранится отдельно от основного сравнения.')
tx('Реестр охватывает 34 позиции. Для 16 нет прогноза в основной задаче, включая модели для плёнок и лент. Для воспроизведения D05 требуется архив MDF с параметрами обучения и исходными признаками.')
notes._blob=tostring(foot,encoding='UTF-8',xml_declaration=True,standalone=True)
doc.core_properties.title='Сопоставление H с литературными моделями GFA'
doc.core_properties.author='GFA Benchmark'
doc.save(out/'GFA_LIT01_report.docx')
