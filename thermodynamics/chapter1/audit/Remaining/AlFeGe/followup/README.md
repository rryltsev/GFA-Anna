# Fe–Ge LIQUID для Al–Fe–Ge при 1740 К

Дополнительная проверка 31 декабря 2026 г. **TCAL11 подтверждает оценку всех трёх пар.** Открытых численных функций взаимодействия LIQUID Fe–Ge в проверенных материалах не найдено. У [17 составов № 761–777](../results/archive17.csv) статус прежний. В охват C₂ и C₃ добавлено 0 точек. [Диагностическая аппроксимация](../results/diagnostic17.csv) остаётся отдельным расчётом энтальпии.

## Каталоги термодинамических баз

- [TCAL11, с. 16](https://thermocalc.com/wp-content/uploads/Documentation/Databases/Thermodynamic/tcal11-technical-info.pdf#page=16). В матрице оценённых пар отмечены Al–Fe, Al–Ge и Fe–Ge (строка Ge, столбец Fe). В перечне троек на с. 17 Al–Fe–Ge не указана. На с. 43 перечислены FE2GE1, FEGE_ETA и FE6GE5, на с. 68 описана одноподрешёточная LIQUID. Галочка в матрице не даёт коэффициентов, температурного диапазона и даже гарантии ненулевого вклада Fe–Ge в энтальпию жидкости.
- [TCAL10, с. 11–12](https://www.engineering-eye.com/THERMOCALC/details/db/pdf/thermo-calc/02/TCAL10_technical_info.pdf#page=11). Та же картина охвата пар и тройки.
- [TCCU7, с. 13](https://thermocalc.com/wp-content/uploads/Documentation/Databases/Thermodynamic/tccu7-technical-info.pdf#page=13). Ячейка Fe–Ge пустая. В списке оценённых пар [PanNoble 2025, с. 9–10](https://computherm.com/docs/PanNoble_DB_Manual.pdf#page=9) эта пара также не указана.

SHA-256 проверенных PDF, без копий самих баз

| Справочник | SHA-256 |
|---|---|
| TCAL11 | 04fb9ca9087a3d8af53fe7b9caa9fbdf763f8139ea4bbd1b0aaf4c9dcac222a5 |
| TCAL10 | dfee6fed67632283c93dd8b7e223663f77b0f31f1491f3ff03bca3701c98641b |
| TCCU7 | be2d1948f046a0584eea08d2aed63a9feda67a6da05884c51cc65c054b5321a1 |
| PanNoble | edd15138133ea1d0c030e1287b58974881d68b3fa84bec4574f87b54aadd5757 |

## Первоисточники

1. Главный запрос для библиотеки — [Guo Yao-De, NTHU, 2022, 110NTHU5063033](https://ndltd.ncl.edu.tw/cgi-bin/gs32/gsweb.cgi/login?o=dnclcdr&s=id%3D%22110NTHU5063033%22.&searchmode=basic), *Phase equilibria of Co-Fe-Ge ternary system: Experimental measurements and Calphad calculation*. [Каталог университета G021090325060](https://etd.lib.nycu.edu.tw/cgi-bin/gs32/hugsweb.cgi?o=dnthucdr&s=id%3D%22G021090325060%22.&searchmode=basic). Запросить § 4.2.1, с. 111–113, § 4.2.2, с. 114–120 и TDB для Fe–Ge. Доступ к тексту требует ручной проверки. Нужны все порядки L, ориентация пары, интервалы, ссылки на функции и модель фазы. [Статья 2024 г.](https://doi.org/10.1016/j.calphad.2024.102682) описывает опыт Co–Fe–Ge при 950 °C. Наличие опубликованной таблицы LIQUID в ней не подтверждено.
2. [Landolt–Börnstein, с. 160, рис. 4–5](https://users.encs.concordia.ca/~tmg/images/2/29/Landolt_Fe-x.pdf#page=9) ведёт к энтальпиям [80 Sha1] и избыточной энергии Гиббса [85 Fro1] при 1873 К. Одна изотерма G не задаёт производную по T при 1740 К. У Nunoue и Kato проверены библиографические сведения об [активностях при 1550 °C](https://doi.org/10.1007/BF02657752) и [диаграмме выше 1050 °C](https://doi.org/10.1007/BF02651663). Параметры LIQUID по ним не подтверждены.
3. [Работа о переохлаждении Fe–Ge 2005 г.](https://doi.org/10.1016/j.actamat.2005.03.053), [табл. 1](https://citeseerx.ist.psu.edu/document?doi=d69fdd60dfe545c41ba47cbf7e7544a2a30c9a9e&repid=rep1&type=pdf#page=8), содержит теплофизические и кинетические величины. Коэффициент Гиббса–Томсона не позволяет рассчитать G смешения. [Hou и др., 2025](https://doi.org/10.1063/5.0253749) исследуют рост кристаллов, проверена аннотация. [Kardellass, 2016](https://doi.org/10.83129/toubkal-23979) рассматривает раздельные системы Ho–Ni–Fe и Ho–Ni–Ge.

Дополнительно проверены названия Fe–Ge, Ge–Fe и Co–Fe–Ge в OpenAlex и доступные ответы DataCite. Поиск Figshare по DOI статей 10.1016/j.calphad.2024.102682, 10.1063/5.0253749 и 10.1016/j.jallcom.2022.164178 не вернул связанных наборов. Это не исключает приложения у издателя. Проверка Zenodo ограничена HTTP 403.

## Воспроизводимый расчёт при доступе к TCAL11

Зафиксировать выпуск базы, настройки модели и давление (предлагается 101325 Па). При 1740 К рассчитать HM для однородной LIQUID по всем 17 составам и трём чистым жидкостям, включая переохлаждённое Fe. Для HM в Дж/моль атомов вычислить ΔH = (HM − Σ xᵢ HMᵢ) / 1000 в кДж/моль атомов. Отдельно проверить равновесие со всеми фазами. До классификации C₂ установить, как выполнена экстраполяция и есть ли тройные члены. Отсутствие системы в списке оценённых троек само по себе этого не доказывает. Расчёт с TCAL11 не выполнялся.
