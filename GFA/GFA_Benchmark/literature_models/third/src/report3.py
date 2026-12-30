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
    p=sec.header.paragraphs[0];font(p.add_run('GFA     /     LIT-03          '+snap+'      •      '+name),9.4,True,accent)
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
doc=init('Проверка пяти публикаций')
summ=read('summary')
a=summ.query("variant=='strict'").set_index('model_id')
d=read('labels')
papers=read('papers')
dl=read('downloads')
s=a.loc['H']
title('Какие результаты удалось повторить')
text(f'{snap}   /   {len(d)} составов   •   {d.system.nunique()} систем   •   {d.source_group.nunique()} источников   •   {int(s.pairs)} сравнимых пар',11.6,True,accent,10)
if r9:
    text('На девяти системах CNN Zhang чаще других проверенных здесь моделей верно упорядочивает пары составов. Для прогноза диаметра она даёт большую ошибку. При выборе двух составов ни у одной из новых моделей нет убедительного преимущества перед H.',11.5)
else:
    text('Сводка относится к новой панели. Исторические проверки таблиц и опубликованных весов сохраняют исходные выборки авторов. Для интерпретации переноса сравните охват, ошибки и парные эффекты в новой книге.')
head('Сверка с публикациями')
table(['Работа','Что удалось проверить','Что ограничивает вывод'],[
['Zhang, 2022','Разобраны все 1 888 строк приложения. Восстановлены матрица 10 × 10 и слои CNN.','Разбиение и веса авторов отсутствуют. Полученные метрики отличаются.'],
['He, 2026','Получены код, данные и веса GMR-Net. Для FullModel до поправки совпали 198 из 198 прогнозов.','После поправки XGBoost совпадают 175–182 прогноза в зависимости от запуска.'],
['Bhatt, 2007','Критерий разделяет 4 аморфных и 6 кристаллических проб на прутках 3 мм.','Проверка при одном диаметре не устанавливает критический размер.'],
['Rao, 2012','В таблице 3 для 15 из 17 значений PHS расхождение меньше 0,01 кДж/моль.','Остались расхождения для Be и для примеров с Fe в таблицах 1 и 2.'],
['Vincent, 2012','Все 16 значений PHS в таблице 1 совпали в пределах 0,01 кДж/моль. Совпали 4 выбора из 4.','Подтверждены расчёты для перечисленных авторами составов. Перенос требует данных о других парах.']
],[2.75,7.35,7.05],3,10.1)
head('Как отделены два эксперимента')
text('Первый эксперимент проверяет числа статей на их собственных данных. Второй проверяет перенос на неизвестную систему. Из обучения исключены связанные системы, источники и повторяющиеся составы. Все новые варианты для бенчмарка имеют статус частично проверенной адаптации.')
if r9:
    text('В приложении Zhang 15 составов точно совпали с R9, в исходной выборке He совпал один. Для Ho₅₅Al₂₅Co₂₀ оба источника дают 3 мм, а R9 даёт 5 мм. В R9 сохранены 5 мм. Данные статей не добавлялись в обучающие ряды бенчмарка.',10.8,True,accent)
if r9:
    head('Выбор двух плавок из списка')
    text('Если сначала оставить по H верхние 20 % списка, но не меньше двух составов, а затем выбирать по CNN Zhang, вероятность найти максимум составит 47,78 %. При случайном первом отборе и той же CNN получается 40,87 %. Для He с XGBoost эти значения равны 33,49 % и 39,77 %. Выигрыш зависит от второго этапа.')
text('Исходные H и H15 сохранены. Архивные прогнозы He выделены в отдельную диагностику. Для сопоставления служат листы «Совпадения» и «Таблица 2 M11».',10,False,gray)
title('Ранжирование и точность диаметра',True)
text('Основной режим strict. Сначала усредняются серии внутри системы, затем системы с равными весами. Для нейросетей прогноз усредняется по трём начальным состояниям. В таблице приведены выбранные ориентиры и все новые варианты.')
def score(k):
    x=a.loc[k]
    return [k,int(x.points),pc(x.C),pc(x.hit2),n(x.mae),n(x.regret2)]
table(['Метод','Точек','C, %','Hit@2, %','MAE, мм','Потеря, мм'],[score(k)for k in ['H','H15','M10_RF','Z23_DNN','CTRL_CNN100','Z22_CNN','Z22_all','Z22_clip','M11_NN','M11_XGB','PHS','PHS_Bhatt_gate','PHS_Bhatt_Gallego','PHS_Gallego','PHS_Gallego_gate','PHSS_Gallego','negP']],[4.7,1.7,2.15,2.65,2.7,3.25],1,9.8)
text('C — доля верно упорядоченных пар с разным D. Hit@2 — вероятность включить хотя бы один максимум в две плавки при случайном разрешении равенств. Потеря — разница между максимумом ряда и лучшим из двух выбранных диаметров. MAE — средний модуль ошибки.',9.8,False,gray,4,6)
head('Сравнение с H')
if r9:
    text('У Zhang преимущество по C составляет 14,33 п. п. При парном бутстрепе по системам 95%-й интервал от −1,27 до +28,89 п. п. включает ноль. По MAE сеть хуже H на 2,213 мм с интервалом от +0,894 до +3,515 мм.')
    text('После поправки XGBoost ошибка He выше ошибки H на 0,251 мм. Интервал от −0,113 до +0,598 мм не позволяет уверенно установить направление различий. H15 покрывает одну систему, поэтому в общем рейтинге его учитывать нельзя.')
    text('Интервалы описывают отдельные ретроспективные сравнения без поправки на выбор лучшего варианта. При семи источниках выводы предварительные.',10,False,accent)
else:
    text('Парные сравнения по системам и по источникам с 95%-ми интервалами приведены на листе «Сравнения». Положительный эффект в paired.csv означает преимущество базового метода. Частичное покрытие не даёт основания для сравнения на всей панели.')
title('Что меняется от системы к системе',True)
p=doc.add_paragraph();p.alignment=1;p.paragraph_format.space_after=Pt(2)
p.add_run().add_picture(str(out/'systems.png'),width=Cm(16.75))
text('Слева выше ценится большая доля верных пар. Пунктир соответствует случайному порядку. Справа меньшее значение означает более точный прогноз диаметра. Пустое место означает отсутствие оценки.',9.8,False,gray)
if r9:
    head('Для чего полезна CNN Zhang')
    text('По C сеть опередила H в восьми системах из девяти. В Mg–Yb–Zn преимущество у H. По ошибке диаметра картина обратная. Только в Mg–Yb–Zn сеть оказалась точнее H. На четырёх сериях с единственным лидером ни H, ни Zhang, ни He с поправкой не включили лидера в две первые плавки.')
    head('Проверка на подмножествах')
    text('При исключении четырёх систем с точными совпадениями в архивах остаются 74 состава в пяти системах. C для Zhang и H составляет 60,21 % и 46,34 %, MAE — 3,492 и 0,504 мм. При исключении также надсистем, включая синтетические, остаются лишь 20 точек в двух системах. Это сравнение подмножеств уже рассчитанных прогнозов. Архивные строки в обучении отсутствовали.')
    text('Если исключить четыре системы, выделенные по принципу упаковки атомов, остаются пять систем. Для Zhang и H получено C = 71,61 % и 59,19 %, MAE = 3,869 и 1,812 мм. Новые серии с единственным максимумом и измерениями по обе стороны от 5 мм особенно важны для проверки отбора.')
    head('Отдельное обучение на данных прежнего раунда')
    text('В режиме blocked ошибка He с XGBoost составила 1,628 мм, H — 1,809 мм, Zhang — 2,745 мм. Порядок методов зависит от доступной обучающей выборки. Таблица строгой проверки приведена на предыдущей странице.',10.7,True,accent)
else:
    text('Полные результаты по всем системам находятся в by_system.csv. Для сравнения после исключения систем с архивными совпадениями служит sensitivity.csv. В расчёте подмножеств прогнозы фиксированы.')
title('Что показали архивы нейросетей',True)
head('Zhang. Состав как двумерная матрица')
text('На входе 100 атомных долей по порядку элементов от H до Fm. Две свёртки 3 × 3 по 24 канала, максимальное объединение 2 × 2, слои 128, 32 и 1. Обучение по MAE длится 5 000 эпох, размер пакета до 128. Линейный выход, Adam с шагом 0,001 и отсутствие дополнения по краям приняты при реконструкции.')
text('После нормировки 1 888 формул дают 1 743 уникальных состава. У 23 повторяющихся составов различаются диаметры. Девять строк отмечены из-за отклонения суммы от 100 ат. %. Исходные строки сохранены.')
hist=read('methods/z22/history/summary')
table(['Тест','Точек','R²','MAE, мм','RMSE, мм'],[['Статья, табл. 1',385,'0,8137','1,4374','2,4061']]+[[lab,int(v.n),n(v.r2,4),n(v.mae,4),n(v.rmse,4)] for lab,v in zip(['Новый случайный раздел','Общие точки до исключений','Те же точки после исключений'],hist.iloc[[1,2,4]].itertuples())],[7.4,1.8,2,2.8,3.15],1,10)
text('При нашем разбиении 1 503 / 385 общим для обучения и теста оказался 41 состав. Исключение сомнительных строк и удаление из обучения составов теста оставило 1 451 / 383 строки. Это один совместный тест чувствительности. Индексы авторов неизвестны.',10.3,False,gray,5,5)
if r9:
    text('На R9 у CNN 37 из 120 средних прогнозов отрицательны. Ограничение снизу нулём снижает MAE с 3,453 до 2,479 мм и меняет порядок из-за равных оценок. В strict все обучающие значения ≥ 1 мм, поэтому Z22_all совпал с Z22_CNN. В blocked обучающих строк 41 и 35 соответственно.',10.6,True,accent)
head('He. Проверка GMR-Net до и после поправки')
text('В архиве 792 обучающие и 198 тестовых строк. Три разных состава встречаются в обеих частях. Из 78 показателей таблицы 2 при пересчёте по сохранённым прогнозам совпали 59 после округления. Для Mixup среднее R² равно 0,882, как в статье. Для полной модели без дополнения данных получено 0,867 при опубликованном 0,858.')
text('При расчёте из весов FullModel погрешность сети на 198 точках не превышает 0,000008 мм. Для проверки поправки применён допуск 0,0001 мм. Расхождения зависят от округления признаков дерева. Варианты Mixup и CutMix подтверждены частично.')
if r9:
    text('Архивный словарь не содержит Yb и покрывает 56 из 120 составов. При обучении заново на R9 поправка получена по 2 829 внутренним отложенным прогнозам. Скрытые признаки разных сетей могут быть несопоставимы.',10,False,gray)
title('Физические критерии и карты составов',True)
text('В формулах статей PHS = Hₘᵢₓ M и PHSS = PHS · S, где M — безразмерная энтропия размерного рассогласования, S = −Σ xᵢ ln xᵢ. Для ранжирования знак развёрнут. Более высокому баллу соответствует более перспективный состав. Перевод в мм калибруется по обучающим данным.')
text('С прежними константами формулы воспроизводят баллы PHS и −P. В вариантах Gallego использованы направленные теплоты растворения. Для систем бенчмарка их оценили по модели Миедемы. В вариантах gate вне интервала S балл равен нулю. У Bhatt принят интервал 0,8–1,0, у PHS с ковалентными радиусами 0,9–1,0.')
head('Проверка 109 записей из трёх работ')
text('Для Zr45Cu49Al6 в двух таблицах Bhatt указаны −6,7 и −6,2 кДж/моль. Расчёт даёт −6,37. Для Fe70Zr10B20 получено −10,75 при −5,65 у Rao. Для всех десяти строк таблицы 3а Rao коэффициенты R² линейной связи с D равны 0,279 для PHS и 0,341 для PHSS. На рисунке 2 авторы использовали пять точек.')
if (out/'localization.png').exists():
    head('Где оказываются составы с D ≥ 5 мм')
    p=doc.add_paragraph();p.alignment=1;p.paragraph_format.space_after=Pt(2)
    p.add_run().add_picture(str(out/'localization.png'),width=Cm(16.75))
    text('Зелёным отмечена пятая часть площади с наибольшим баллом на сетке из 40 000 ячеек. Значки показывают измеренные составы. Числа под картами показывают охват точек с D ≥ 5 мм. Граничные равенства учтены пропорционально.',9.6,False,gray,4)
if r9:
    text('Только две системы R9 содержат точки с D ≥ 5 мм. В Al–Co–Ho область H захватывает все 17 опытов, а в Ce–Cu–Ga область He охватывает все 8 опытов. В обоих случаях вместе с лучшими попадают и все остальные составы. Обобщать это на другие системы пока рано.',10.5,True,accent)
title('Что ещё скачать и что уточнить',True)
text('Все пять присланных PDF обработаны. Приложение Zhang и опубликованные материалы GMR-Net сохранены. Из прежнего первоочередного списка остался архив Ward. По ссылкам из работ о физических критериях добавлен один новый PDF.')
head('1   /   Ward и соавторы, 2018. Архив данных')
p=text('');link(p,'Открыть запись Materials Data Facility',dl.url.iat[0]);font(p.add_run('     DOI 10.18126/M2662X'),10,False,gray)
text('В разделе Get the Data перейти в Globus и сохранить каталог publication_1106 целиком. Нужны training_data.json, скрипты, настройки WEKA и материалы OQMD, если они включены. Статья и приложение Ward уже есть. Для архива требуется вход.')
head('2   /   Niessen и соавторы, 1983. Новый источник')
p=text('');link(p,'Model predictions for the enthalpy of formation of transition metal alloys II',dl.url.iat[1])
text('Calphad 7, 51–70. Нужен полный PDF с таблицей теплот растворения в жидких сплавах и примечаниями. Это ссылка 16 у Rao. По ней можно проверить входные данные для направленных пар и границы применимости формул.')
head('Что могут уточнить авторы')
table(['Работа','Недостающие сведения для точного повторения'],[
['Zhang','Индексы раздела 1 503 / 385, очистка строк, масштаб долей, дополнение границ, оптимизатор, исходные веса и пояснение к таблице 1.'],
['He','Версия репозитория для таблицы 2, выбранные веса по состояниям, версии библиотек и схема расчёта остатков.'],
['Bhatt','Неокруглённые теплоты и радиусы, координаты пересечений изолиний и два разных значения для Zr45Cu49Al6.'],
['Rao и Vincent','Диаметры атомов, поправки для B, C и Be, исходные расчёты для сплавов с Fe, пять строк рисунка 2 Rao.']
],[3.15,14],2,10)
head('Полученные первоисточники')
for row in papers.itertuples():
    p=text('',after=2);link(p,row.authors,'https://doi.org/'+row.doi,10)
    font(p.add_run('    '+row.doi),9.4,False,gray)
    if isinstance(row.additional_url,str):
        font(p.add_run('    /    '),9.5,False,gray)
        link(p,'CSV издателя' if row.model_id=='Z22' else 'Архив GMR-Net',row.additional_url,9.5)
text('В download_first.csv собраны обе ссылки для скачивания. В downloads.csv также сохранены запросы по остальным методам. Команды повторения и проверка файлов приведены в README.md.',9.9,False,gray,0,7)
doc.save(out/'GFA_LIT03_report.docx')
