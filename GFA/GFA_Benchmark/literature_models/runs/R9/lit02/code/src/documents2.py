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
    p=sec.header.paragraphs[0];font(p.add_run('GFA     /     LIT-02          '+snap+'      •      '+name),9.4,True,accent)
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
dl=read('downloads')
doc=init('Список для скачивания')
title('Что скачать для воспроизведения моделей')
text('В первую очередь нужны две статьи о прогнозе критического диаметра по составу. Ссылки под названиями ведут к издателям. Сохраняйте PDF с рисунками и все файлы приложений в исходном формате.')
def entry(i,label):
    r=dl.iloc[i]
    head(label)
    text(r['item'],10.5,True,ink,3)
    p=text('',after=3);link(p,r.url.replace('https://doi.org/','DOI  ') if i!=2 else 'Карточка MDF   /   10.18126/M2662X   /   Get the Data',r.url)
    text(r.need+' '+r.access,10.4,False,gray,5)
entry(0,'1   /   Z22. Как авторы кодируют состав')
entry(1,'2   /   M11. Как строится граф и исправляется прогноз')
entry(2,'3   /   D05. Архив для продолжения первой очереди')
head('Как разложить файлы')
text('Для статей создайте папки Z22 и M11. Основные тексты удобно назвать Z22.pdf и M11.pdf. Имена приложений лучше оставить исходными. Для Ward сохраните отдельный архив D05. Вход в Globus выполняется через учётную запись пользователя.')
text('Приложение к GMR-Net уже получено. В нём есть описание 30 глобальных признаков, но остаются вопросы к графу и поправке на остатки. Нужные сведения перечислены на следующей странице.',10.3,False,gray)
title('Дополнительные источники',True)
text('Три статьи ниже уточняют физические критерии предыдущей очереди. Их можно скачать после двух основных работ.')
entry(3,'4   /   PHS. Термины и исходные энтальпии')
entry(4,'5   /   PHSS. Термодинамическая часть')
entry(5,'6   /   PHSS. Упаковка и ограничения')
head('Если PDF не содержит данных для расчёта')
table(['Метод','Что запросить у авторов'],[
['Z22','Код формирования 10×10, обученную сеть, один состав с входной матрицей и ожидаемым Dmax, идентификаторы обучающих и проверочных строк.'],
['M11','Скрипт построения графа для невиданных пар, исходный порядок 74 признаков, веса и предсказания до и после коррекции.'],
['D20, Z23','Контрольные веса и разбиения. Для D20 также нужны маски пропусков, для Z23 — код выбора компонентов и расчёта их весов.'],
['X21, M10','Определение Cm и версию констант Xiong. Для Dmax-ProtoNet нужны происхождение строк, вариант с Yb и настройки контрольного леса.']],[3.0,14.2],2,9.8)
text('Полный перечень дан на листе «Загрузки» и в downloads.csv. Статьи и приложения к D20, Z23 и X21, а также код и базовые веса M10 уже имеются. Повторная загрузка этих материалов не требуется.',10.2,False,gray,0,7)
doc.save(out/'GFA_LIT02_downloads.docx')
doc=init('Вторая очередь литературных моделей')
sm=read('summary');v=sm[sm.variant=='strict'].set_index('model_id');b=sm[sm.variant=='blocked'].set_index('model_id')
d=read('labels');by=read('by_system').query("variant=='strict'")
ns=d.system.nunique()
title('Прогноз диаметра по составу сплава')
text(f'{ns} систем   /   {len(d)} составов   /   {d.source_group.nunique()} первоисточников   /   {int(v.loc["H","pairs"])} различимых пар',11.5,True,accent,9)
table(['Метод','Проверенные входы и расчёт','Граница воспроизведения'],[
['D20','39 признаков состава. Два варианта сети Forrest и Greer.','Переобучение с температурными метками и без них. Авторских весов нет.'],
['M08','HotCrab с кодом элемента. Отдельная проверка mat2vec.','Перенос архитектуры на Dmax. У mat2vec не установлен состав корпуса.'],
['M10','Две исходные модели, новый трансформер DPN и контрольный лес.','Исходные веса проверены на 198 записях. В новом словаре есть Yb.'],
['Z23','Стек и три компонента. Второй уровень обучен по прогнозам вне обучения.','Адаптация. Правило взвешивания взято из уравнения 2 статьи.'],
['X21_R','Регрессия для D ≥ 5 мм. Отдельная модель смеси для всех диаметров.','Вместо Cm использовано Cp. Нижняя регрессия добавлена здесь.'],
['M12','Доли, физические и случайные свойства одинаковой размерности.','Контроль Liu перенесён с классификации на регрессию.'],
['Z22','Установлены размер 10×10 и диапазон элементов H–Fm.','Исходное кодирование и слои не подтверждены. Есть свой контроль CNN.'],
['M11','Приложение S1–S6, 30 глобальных признаков, частоты пар.','Полный GMR-Net не восстановлен. Лес на S4 служит отдельным контролем.']],[2.1,7.55,7.55],3,10.1)
head('Как читать результаты')
text('В каждой внешней проверке исключены соответствующая система, её надсистемы, совпавшие составы и первоисточники. Показатели усреднены по системам с равными весами. Три состояния обучения объединены до ранжирования. Исходные H и H15 сохранены.')
if r9:
    text('Контрольный лес M10_RF дал MAE 1,209 мм, откалиброванный H — 1,240 мм. Интервал 95% для разности MAE леса и H от −0,349 до +0,247 мм включает ноль. Точность на другой системе остаётся неопределённой.',11,True,ink)
text('Оценка ретроспективная. Файл queue2.tsv связывает все восемь позиций с версиями расчёта. Пробелы в материалах перечислены отдельно.',10.2,False,gray)
title('Ошибка диаметра и выбор двух составов',True)
text('MAE и RMSE приведены в миллиметрах. Для C учитывается половина балла при ничьей. Hit@2 — вероятность найти хотя бы один измеренный максимум за две плавки. Последний столбец показывает потерю диаметра относительно лучшего опыта в серии.')
main=[('H, калибровка','H'),('RF проекта','RF'),('Медиана','Median'),('Forrest, 6 выходов','D20_multi'),('Forrest, 1 выход','D20_single'),('HotCrab','M08_CrabNet'),('Dmax-ProtoNet','M10_DPN'),('M10, контроль RF','M10_RF'),('Stack-Dmax','Z23_stack'),('Компонент DNN','Z23_DNN'),('Компонент XGB','Z23_XGB'),('Компонент KNN','Z23_KNN'),('Xiong, смесь','X21_mix'),('Liu, только доли','M12_frac'),('Контроль CNN','CTRL_CNN100'),('Контроль S4','CTRL_S4_RF')]
table(['Метод','Систем','MAE','RMSE','C, %','Hit@2, %','Потеря, мм'],[[s,int(v.loc[k,'systems']),n(v.loc[k,'mae']),n(v.loc[k,'rmse']),pc(v.loc[k,'C']),pc(v.loc[k,'hit2']),n(v.loc[k,'regret2'])]for s,k in main],[4.16,1.65,1.77,1.88,1.95,2.65,3.14],1,9.7)
head('Что меняется при другом обучении')
if r9:
    text('После полной изоляции R9 обучение ограничено 41 записью R7. У DPN ошибка составляет 1,212 мм, у контрольного леса M10_RF — 2,549 мм. Порядок этих методов по MAE меняется. Результат одного режима нельзя переносить на другой.')
    text('У Stack-Dmax C составляет 35,04%, у входящей в него DNN — 66,28%. Для DNN разность C относительно H равна +12,94 п. п. Интервал 95% по системам от −6,02 до +30,49 п. п. Оценка получена при сравнении нескольких вариантов на одной панели.')
    text('Средняя ошибка H на составах от 5 мм достигает 5,084 мм. При планировании крупных отливок общая MAE 1,240 мм занижает ожидаемую ошибку для этой группы.',10.7,True)
else:
    text('В режиме blocked вся расширенная панель изолирована от обучения. Оценки по системам и размеры доступного обучения приведены на листе «Блокировка» и в training_index.csv.')
title('Где меняется качество прогноза',True)
text('Средняя абсолютная ошибка по системам, мм. Показаны многозадачная сеть Forrest, HotCrab, трансформер DPN, контрольный лес M10 и компонент DNN из Stack-Dmax.')
m=by.pivot(index='system',columns='model_id',values='mae')
table(['Система','H','Forrest','HotCrab','DPN','Лес M10','DNN'],[[s.replace('-','–')]+[n(m.loc[s,k]) if k in m else '—' for k in ['H','D20_multi','M08_CrabNet','M10_DPN','M10_RF','Z23_DNN']]for s in m.index],[3.16,2.05,2.34,2.53,2.15,2.78,2.19],1,9.9)
if r9:
    text('При исключении из сводки четырёх серий с предварительным отбором по упаковке C для H возрастает с 53,35 до 59,19%. В самих четырёх сериях C равна 46,04%. У DNN в этих двух подгруппах C близка к 66%. Прогнозы для этой проверки оставлены неизменными.',10.5,False,gray,5,6)
head('Отбор по площади и по списку')
if r9:
    text('Для 20% площади и порога 5 мм имеются две информативные серии. H сохраняет все четыре хорошие точки Al–Co–Ho вместе со всеми 17 испытанными составами и ни одной из пяти хороших точек Ce–Cu–Ga. HotCrab, DPN и обе сети Forrest не захватывают испытанные точки этих двух серий. Неизмеренная часть диаграммы остаётся неизвестной.')
    text('В смеси Xiong на Ce–Cu–Ga сохранены 3 из 5 хороших составов и ни один из трёх остальных. В Al–Co–Ho не сохранено ни одного. На карте Cu–Mg–Yb в сетке из 40 000 ячеек одна ячейка не имеет оценки X21_C и смеси. Такая карта исключена из сводки площади.')
text('В списке остаётся не менее двух составов. При бюджете 20% фактическая доля равна '+pc(read('funnel_summary').query("filter=='H' and second=='RF' and q==0.2").fraction.iloc[0])+'%. В таблице указан Hit@2 и средняя потеря диаметра за две плавки после каждого фильтра.')
a=read('funnel_summary').query('q==0.2').set_index(['filter','second'])
table(['Второй этап','H, %','Случайно, %','H, мм','Случайно, мм'],[[label,pc(a.loc[('H',k),'hit2']),pc(a.loc[('Random',k),'hit2']),n(a.loc[('H',k),'regret2_mm']),n(a.loc[('Random',k),'regret2_mm'])]for label,k in [('RF проекта','RF'),('Forrest, 1 выход','D20_single'),('DPN','M10_DPN'),('DNN','Z23_DNN'),('Внутренний выбор','inner_selected')]if ('H',k)in a.index and ('Random',k)in a.index],[4.55,2.1,3.85,2.6,4.1],1,9.7)
text('Внутри обучения сравнивались X20_RF и DU22_Magpie. Наблюдаемые различия зависят от второго этапа. Для проверки фильтра нужны новые смешанные серии.',10,False,gray,0,6)
title('Контроль источников и расчёта',True)
def source(label,url,body):
    p=text('',after=6);link(p,label,url,10.8);font(p.add_run('   '+body),10.5)
doi='https://doi.org/'
source('Forrest и Greer',doi+'10.1039/D2DD00026A','В исходном CSV 6637 строк. До объединения повторов 341 пропуск диаметра после заполнения −1 может превратиться в 0,15 мм. В расчёт включены только измеренные диаметры стержней. Дополнительные температуры передаются как метки обучения. У 28 составов есть совпадения с R9, для Ho55Al25Co20 расходятся 3 и 5 мм. В R9 сохранено 5 мм.')
source('Wang и соавт.','https://doi.org/10.1038/s41524-021-00545-1','В HotCrab применено отдельное двоичное представление каждого элемента. При использовании mat2vec C составляет '+pc(sm[(sm.model_id=='M08_mat2vec')&(sm.variant=='diagnostic')].C.iloc[0])+'%. Этот вариант рассматривается отдельно из-за неизвестного пересечения текстов.')
source('Zhao и соавт.',doi+'10.1088/1402-4896/ae8ac8','На 198 исходных строках для базовых весов и Mixup получены R² 0,881055 и 0,894087. Эти строки использованы для выбора эпохи. При новом обучении DPN эпоху выбирали внутри обучения по отдельному источнику. Опубликованный RF воспроизведён частично, R² 0,822 при ориентире 0,833.')
source('Zeng и соавт.',doi+'10.1016/j.jnoncrysol.2023.122693','KNN, XGB и DNN зафиксированы по статье. Второй уровень обучен на внутренних прогнозах с исключением источника. Повторно проверены коэффициенты регрессии и карты трёх разрешений. Ошибки компонентов и их корреляции хранятся в controls/z23_check.csv внутри каталога methods.')
source('Xiong и соавт.',doi+'10.1016/j.commatsci.2021.110362','Условная регрессия применяется ко всем кандидатам. При отдельной проверке на измеренных D ≥ 5 мм средняя ошибка по точкам равна '+n(read('x21_observations').query("variant=='strict'").conditional_error.mean())+' мм. В X21_mix два прогноза взвешены вероятностью X21_C. Этот вариант добавлен для безусловной оценки.')
source('Liu и соавт.',doi+'10.1016/j.actamat.2022.118497','При пяти свойствах на элемент MAE на физических и случайных значениях равна '+n(v.loc['M12_phys5','mae'])+' и '+n(v.loc['M12_random5','mae'])+' мм. При 22 свойствах — '+n(v.loc['M12_phys22','mae'])+' и '+n(v.loc['M12_random22','mae'])+' мм. Случайная таблица одна для всех разбиений, поэтому её отдельные успехи требуют проверки.')
head('Два метода ждут полного текста')
source('Zhang и соавт.',doi+'10.1016/j.jnoncrysol.2022.121846','В CTRL_CNN100 доли размещены построчно по атомному номеру. Два свёрточных слоя и 100 эпох выбраны для собственного контроля. Результат не подтверждает воспроизведение Z22.')
source('He и соавт.',doi+'10.1016/j.jnoncrysol.2026.124254','В CTRL_S4_RF лес использует 30 глобальных признаков из S4 с проектными константами. В девяти строгих фолдах R9 только 4 из 27 пар элементов тестовых троек имели ненулевую совместную частоту в обучении. Для полного графа нужен авторский алгоритм обработки пропущенных пар.')
text('Проверка по идентификаторам доступна в predictions.csv и seeds.csv. В paired.csv положительный эффект обозначает преимущество указанного ориентира. Полные описания обучения и лицензий приведены в каталоге code.',9.9,False,gray,0,6)
doc.save(out/'GFA_LIT02_report.docx')
