"""Generate a consolidated download queue. The old numerical identifiers are stable."""
from pathlib import Path as P
import csv,re
root=P('literature_request');R=P('round8')
add=[
(47,'Dmax','Cu–Mo–Zr и Cu–Ta–Zr','J. Xia и др. (2006). Ternary bulk metallic glasses formed by minor alloying of Cu8Zr5 icosahedron. Applied Physics Letters 88, 101907','10.1063/1.2183367','Две серии Cu–Zr с добавками. Для Mo и Ta проверить число разных составов, метод литья, подписи и наличие индивидуального критического диаметра. Одна статья может дать две тройки, но число точек заранее неизвестно. Другие добавки в статье исключены по истории.'),
(48,'Dmax','Al–Fe–Gd','D. Chen, A. Takeuchi, A. Inoue (2007). Thermal stability and magnetic properties of Gd–Fe–Al bulk amorphous alloys. Journal of Alloys and Compounds 440, 199–203','10.1016/j.jallcom.2006.09.064','В открытом тексте есть три предела 2, 1 и 1 мм. Нужны рис. 1, таблицы и абзац об испытанных диаметрах. Остаётся проверить, есть ли ещё два тройных цилиндра в том же протоколе. Вероятность невысока.'),
(49,'Dmax','Al–Co–Sm','S. Peng и др. (2018). Experimental investigation and thermodynamic analysis of glass forming ability of the Al–Co–Sm ternary system. Journal of Non-Crystalline Solids 484, 65–71','10.1016/j.jnoncrysol.2018.01.019','Богатый Al угол. Нужны метод получения и таблица опытов. Проверить геометрию и возможность выделить Dmax стержней. Даже если получены только ленты, полезны фазовые данные о конкурирующих кристаллах.'),
(50,'Dmax','Cu–Zn–Zr','D. Y. Wu и др. (2016). Glass-forming ability, thermal stability of B2 CuZr phase, and crystallization kinetics for rapidly solidified Cu–Zr–Zn alloys. Journal of Alloys and Compounds 664, 99–108','10.1016/j.jallcom.2015.12.187','Только при лёгком доступе. Шесть составов при 2 мм. Сверить, есть ли другие диаметры, и уточнить 7 против 7,5 ат.% Zn на рис. 2c. Работа тех же авторов 2015 г. уже проверена, повторно скачивать её не нужно.'),
(51,'H15','Cu–Mg–Yb','S. De Negri и др. (2016). Yb9+xCuMg4−x (x = 0.034) — A κ-Phase Formed by Lanthanoids. Inorganic Chemistry 55, 8174–8183','10.1021/acs.inorgchem.6b01315','Нужны таблицы кристаллографических данных и условий отжига. Проверить, соответствуют ли Yb2Cu1.83Mg и Yb9.034CuMg3.966 фазам τ3 и τ6 из № 21. Наиболее заметное изменение расчёта связано с первой координатой.'),
(52,'H15','Mg–Yb–Zn','T. Mitani и др. (2006). A metastable icosahedral quasicrystal in the Zn–Mg–Yb alloy system. Philosophical Magazine 86, 361–366','10.1080/14786430500256375','Проверить состав гексагональной Z-фазы и фазы типа Zn17Yb3 после отжига. Важны составы продуктов и температура отжига.'),
(53,'H15','Ag–Mg–Yb, Ca–Mg–Pd, Mg–Pd–Yb','M. L. Fornasini и др. (2002). New TiNiSi-type RMgAg and RMgPd with R=Ca, Yb, and MgZn2-type Ca(Mg,Ag)2 compounds. Journal of Phase Equilibria 23, 57–60','10.1361/105497102770332216','Проверка стехиометрии и интервалов составов сразу в трёх системах. Эквиатомные координаты уже есть в реестре.'),
(54,'H15','Al–Co–Ho','E. A. Balfour и др. (2018). Multiphase Ho36Co48Al16 alloy featuring table-like magnetocaloric effect. Journal of Magnetism and Magnetic Materials 467, 108–113','10.1016/j.jmmm.2018.04.037','Рис. 1–2 и источник выбора фазовой области. Ищем ссылки на изотермическое сечение. Сам образец характеризует одну точку.'),
(55,'H15','Mg–Yb–Zn','T. He и др. (2026). Predicted structures and temperature-dependent stability of Mg–Yb–Zn intermetallic compounds. Intermetallics 199, 109639','10.1016/j.intermet.2026.109639','Только библиография и сопоставление с экспериментом. Рассчитанные структуры самостоятельно не дают допуска к H15.')
]
priority=[47,48,7,10,51,21,52]
old=(root/'Статьи_для_скачивания.md').read_text(encoding='utf-8-sig')
queue=[]
for i in range(7,30):
 start=old.index('**%02d. '%i)
 head,line,doi,msg=old[start:].splitlines()[:4]
 title=re.sub(r'\[([^]]+)\]\(https://doi.org/[^)]+\)',r'\1',line).strip()
 queue.append((i,'Dmax' if i<=17 else 'H15',head.split('. ',1)[1].strip('* '),title,doi.split('[')[1].split(']')[0],msg))
assert [u[4] for u in queue]==(P('round7')/'DOI_remaining.txt').read_text(encoding='utf-8-sig').splitlines()
assert {u[4] for u in add if u[1]=='H15'}==set((R/'phase_search/new_doi.txt').read_text().splitlines())
queue+=add
assert len(set(u[4].lower() for u in queue))==len(queue)==32
def queue_status(i):
 if i in priority:return 'Первая очередь'
 if i in [8,11,13,14,18,19,20,23]:return 'Вне строгой выборки'
 if i in [12,22,25,26,50,54,55]:return 'Справочно'
 return 'Вторая очередь'
queue.sort(key=lambda u: (priority.index(u[0]) if u[0] in priority else 10+['Вторая очередь','Справочно','Вне строгой выборки'].index(queue_status(u[0])),u[0]))
with (root/'Очередь_08.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f,delimiter=';')
 w.writerow(['№','Добавлена','Приоритет','Ветка','Система','Статья','DOI','Ссылка','Что проверить'])
 for i,k,sys,t,d,n in queue:
  w.writerow([i,'да' if i>=47 else 'нет',queue_status(i),k,sys,t,d,'https://doi.org/'+d,n.strip()])
for name,seq in [('Новые_DOI_08',add),('Все_DOI_08',queue),('Приоритет_DOI_08',[u for u in queue if u[0] in priority])]:
 (root/(name+'.txt')).write_text('\n'.join(u[4] for u in seq)+'\n',encoding='utf-8')
md="""# Очередь загрузки статей после восьмого поиска

[Первые 7 DOI](Приоритет_DOI_08.txt) · [9 добавленных DOI](Новые_DOI_08.txt) · [Все 32 DOI](Все_DOI_08.txt) · [Таблица с вопросами к каждой статье](Очередь_08.csv)

Позиции 01–06 получены и разобраны. Сохранена нумерация [исходного списка](Статьи_для_скачивания.md). Новые позиции 47–55 следуют за архивом 30–46. Все 23 оставшиеся позиции из прежней очереди сохранены, приоритет изменён с учётом строгой новизны. Для восьми из них есть пересечение с прежней RF по подмножеству или с прошлым отбором. Их можно отложить. Для старых записей указан статус по материалам исследования без полной повторной проверки доступа.

## С чего начать

**Dmax.** В первую очередь № 47, 48, 07 и 10. Каждую тройку проверяем отдельно. Для зачёта нужны пять разных тройных составов, прямые критические диаметры цилиндров в одном протоколе и минимум три пары с разными диаметрами. По аннотациям нельзя гарантировать, что какая-либо статья даст полный ряд. Полезны таблица или карта с подписью, методика получения, способ подтверждения аморфности и абзац о наибольшем размере.

**Полное сечение для H15.** Выше всех работ с DOI по-прежнему стоит **Ф1**. И. П. Шевченко, В. Я. Маркив, П. П. Кузьменко. «Изотермические сечения (500 °C) диаграмм состояния систем {La, Ce, Pr, Nd}–Cu–Ga». Вестник Киевского университета. Физика. 1987, вып. 28, с. 7–16. ISSN 0372-607X. Встречается заглавие в единственном числе. DOI не установлен. Нужны сечение Ce–Cu–Ga с легендой и таблица фаз. Библиографию подтверждает [диссертация Т. М. Крачан, № 147](https://chem.lnu.edu.ua/wp-content/uploads/2018/06/Дисертація_Крачан.pdf#page=181). Сохраняются архивные позиции Ф2 и Ф3 по Al–C–La из прежнего списка.

**Другие фазовые работы.** № 51 и 21 имеет смысл читать вместе. В № 21 исследовано 0–67 ат.% Cu. № 52 нужен для проверки состава фаз после отжига. Ни одна из пяти добавленных фазовых работ сама по себе пока не подтверждает полное сечение.

**Отдельно нужно приложение.** Для Ni–Nb–S основной текст [Grund и др.](https://doi.org/10.1063/5.0205058) уже получен. Нужно только Supplementary Material с зависимостью размера от состава, в частности обозначение геометрии. В основной статье речь идёт о толщине, поэтому включение в ряд диаметров маловероятно.

## Новые позиции

"""
for i,k,sys,t,d,msg in add:
 md+=f'**{i}. {sys} · {k} · {queue_status(i).lower()}**  \n[{t}](https://doi.org/{d})  \n{msg}\n\n'
md+='## Остаток предыдущего списка\n\n| № | Система | Приоритет | DOI |\n|---|---|---|---|\n'
for i,k,sys,t,d,msg in sorted(queue):
 if i<47:md+=f'| {i:02} | {sys} | {queue_status(i)} | [{d}](https://doi.org/{d.replace("(","%28").replace(")","%29")}) |\n'
md+='\nДля № 08, 11, 13 и 14 новый поиск численных рядов не отменит пересечения с прежним обучением. № 18–20 и 23 остаются полезными для прежней расширенной фазовой проверки. Статьи № 15–17 посвящены одной тройке. Повторно опубликованные результаты не увеличат число составов.\n'
(root/'Очередь_08.md').write_text(md,encoding='utf8')
print('queue',len(queue),'new',len(add),'first',priority)
