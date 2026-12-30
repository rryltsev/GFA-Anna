# Источники расчёта и условия использования

## Опытные данные

V. T. Witusiewicz, F. Sommer. Thermodynamics of liquid Al–Ni–Zr and Al–Cu–Ni–Zr alloys. Journal of Alloys and Compounds 289 (1999), 152–167. [DOI 10.1016/S0925-8388(99)00180-2](https://doi.org/10.1016/S0925-8388(99)00180-2). Исходный PDF из материалов главы. Таблица 1 на с. 154–155, таблица 2 на с. 156, § 3.1 на с. 160, рис. 2d на с. 161. Использованы интегральные энтальпии и пометы о двухфазности. Погрешность задания температуры в аннотации ± 5 К.

Q. Chen, L. H. Huang, H. S. Liu, F. Zheng, Z. P. Jin. Isothermal Sections of Al-Ni-Zr Ternary System at 850 and 1050 °C. Journal of Phase Equilibria and Diffusion 34 (2013), 390–402. [DOI 10.1007/s11669-013-0248-8](https://doi.org/10.1007/s11669-013-0248-8). Внешний контроль по номинальным составам сплавов № 1–10 в табл. 3. После отжига при 1050 °C авторы указывают только твёрдые фазы. Химический анализ относится к отдельным фазам. Для сопоставления берётся номинальный состав всего сплава.

## Открытые описания SGTE

Bengt Hallstedt. The SGTE collection of binary datasets. Calphad 89 (2025), 102833. [DOI 10.1016/j.calphad.2025.102833](https://doi.org/10.1016/j.calphad.2025.102833). Коллекция SGTE в представлении ORCHID распространяется на условиях [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Бинарные файлы в tdb/ приведены без изменения. Тексты исходных файлов сохраняют указания на изменения, выполненные составителем коллекции. Объединение и повторный экспорт AlNiZr_binary_A.tdb выполнены для этого расчёта, с сохранением атрибуции и лицензии на данные. Составители исходных оценок не проверяли это объединение.

Страницы ORCHID с исходными файлами и опубликованными SHA-256 для [Al–Ni](https://data.orchid-project.org/systems/AL-NI.html), [Al–Zr](https://data.orchid-project.org/systems/AL-ZR.html) и [Ni–Zr](https://data.orchid-project.org/systems/NI-ZR.html).

| Вариант | Исходный файл | Публикация |
|---|---|---|
| A • Al–Ni | [AlNi-97Ans.tdb](https://orchid-project.org/data/databases/sgte-binary/AlNi-97Ans.tdb) | I. Ansara, N. Dupin, H. L. Lukas, B. Sundman. J. Alloys Compd. 247 (1997), 20–30. [DOI](https://doi.org/10.1016/S0925-8388(96)02652-7) |
| A • Al–Zr | [AlZr-15Fis.tdb](https://orchid-project.org/data/databases/sgte-binary/AlZr-15Fis.tdb) | E. Fischer, C. Colinet. J. Phase Equilib. Diffus. 36 (2015), 404–413. [DOI](https://doi.org/10.1007/s11669-015-0398-y) |
| A • Ni–Zr | [NiZr-07Wan.tdb](https://orchid-project.org/data/databases/sgte-binary/NiZr-07Wan.tdb) | N. Wang, C. Li, Z. Du, F. Wang. Calphad 31 (2007), 413–421. [DOI](https://doi.org/10.1016/j.calphad.2007.07.001) |
| B • Al–Zr | [AlZr-20Lon.tdb](https://orchid-project.org/data/databases/sgte-binary/AlZr-20Lon.tdb) | Z. Long и соавт. J. Phase Equilib. Diffus. 41 (2020), 623–641. [DOI](https://doi.org/10.1007/s11669-020-00827-z) |
| C • Ni–Zr | [NiZr-20Jan.tdb](https://orchid-project.org/data/databases/sgte-binary/NiZr-20Jan.tdb) | A. Jana и соавт. Intermetallics 116 (2020), 106640. [DOI](https://doi.org/10.1016/j.intermet.2019.106640) |
| D • Al–Zr | [AlZr-01Wan.tdb](https://orchid-project.org/data/databases/sgte-binary/AlZr-01Wan.tdb) | T. Wang, Z. Jin, J.-C. Zhao. J. Phase Equilib. 22 (2001), 544–551. [DOI](https://doi.org/10.1007/s12385-001-0072-4) |
| E • Al–Ni | [AlNi-01Dup-4sl.tdb](https://orchid-project.org/data/databases/sgte-binary/AlNi-01Dup-4sl.tdb) | N. Dupin, I. Ansara, B. Sundman. Calphad 25 (2001), 279–298. [DOI](https://doi.org/10.1016/S0364-5916(01)00049-9) |

Варианты B–E сохраняют остальные два файла из A. В варианте B используется уже скорректированный Б. Халльстедтом коэффициент L₂ для жидкости. В варианте C составитель коллекции опустил часть низкотемпературных интервалов интерметаллидов. Эти особенности зафиксированы в заголовках TDB.

## Проекция ликвидуса

CompuTherm, [PanBMG](https://computherm.com/panbmg), Calculated liquidus projection for Al-Ni-Zr. На [иллюстрации](https://computherm.com/wp-content/uploads/2015/12/PanBMG_1.png) распознаются поля первичной кристаллизации. На опубликованном изображении нет температурных подписей, позволяющих провести контур 1565 К. Численные параметры PanBMG не использованы. Обозначения τ относятся к обозначениям на рисунке, их совпадение с нумерацией других авторов не предполагается.

Сохранены только результаты сопоставления в input/pan_fields.csv. Для воспроизведения скачайте указанную иллюстрацию без преобразования и выполните команду ниже.

```bash
python pan_fields.py PanBMG_1.png
```

Скрипт проверяет SHA-256 иллюстрации. Линейное преобразование по вершинам даёт координаты в пикселях u = 41 + 447,5[x(Ni) + 0,5x(Al)] и v = 442 − 368x(Al). Поля выделены по замкнутым синим линиям и подписанным опорным областям. Классификация сохраняется, если совпадают результаты расширения маски линий на 3 и 4 итерации и ближайшая линия отстоит минимум на 4 пикселя. Положение границ на растровой иллюстрации приблизительно. Отнесение к полю первичной кристаллизации не свидетельствует о наличии кристаллов при температуре измерения.
