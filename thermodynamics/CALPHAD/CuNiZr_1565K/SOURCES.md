# Происхождение данных и атрибуция

## Исходные статьи

1. V. T. Witusiewicz, F. Sommer. Enthalpy of Mixing of Liquid Ni-Zr and Cu-Ni-Zr Alloys. Metallurgical and Materials Transactions B 31 (2000), 277–284. [DOI 10.1007/s11663-000-0046-7](https://doi.org/10.1007/s11663-000-0046-7). Использованы таблицы III–V, уравнение [3] и рис. 5–6. В материалах главы исходный PDF имеет SHA-256 `47d6d066c5710093b799224cebcc31eb6dd1d235298a496ffa05748e3e60a979`.
2. G. N. Hermana, T.-T. Huang, C.-M. Chen, C.-H. Lin, S. Iikubo, Y.-W. Yen. Phase equilibria of the Cu-Ni-Zr ternary systems at 800 °C and thermodynamic assessment and metallic glass region prediction for the Cu-Ni-Zr ternary system. Journal of Non-Crystalline Solids 481 (2018), 612–621. [DOI 10.1016/j.jnoncrysol.2017.12.016](https://doi.org/10.1016/j.jnoncrysol.2017.12.016). Предоставленный экземпляр Article in Press, SHA-256 `910c40b58d6b91b2e0a7939f9e55976036f632b26221653c30b0c5247ca139c4`. Табл. 1 на с. 2, ур. (5) на с. 4, рис. 5–6 на с. 5–6, табл. 3 на с. 7 и обсуждение в § 4.1–4.2. Особенности переноса численных параметров изложены в README. Факсимиле статей и авторские файлы программ не распространяются.

## Бинарные оценки

B. Hallstedt. The SGTE collection of binary datasets. Calphad 89 (2025), 102833. [DOI 10.1016/j.calphad.2025.102833](https://doi.org/10.1016/j.calphad.2025.102833). Источником TDB служит коллекция SGTE в представлении ORCHID. Исходные файлы сохранены с атрибуцией. Лицензия [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Пять CuNiZr_*.tdb собраны для данного расчёта с изменениями, перечисленными в README и database.py. Авторы исходных оценок не отвечают за реконструкцию.

| Система | Оценка | Исходный файл |
|---|---|---|
| [Cu–Ni](https://data.orchid-project.org/systems/CU-NI.html) | S. an Mey, Calphad 16 (1992), 255–260 | [CuNi-92Mey-LB.tdb](https://orchid-project.org/data/databases/sgte-binary/CuNi-92Mey-LB.tdb) |
| [Cu–Zr](https://data.orchid-project.org/systems/CU-ZR.html) | H.-S. Hsiao et al. Calphad 55 (2016), 77–87. [DOI](https://doi.org/10.1016/j.calphad.2016.08.001) | [CuZr-16Hsi.tdb](https://orchid-project.org/data/databases/sgte-binary/CuZr-16Hsi.tdb) |
| [Ni–Zr](https://data.orchid-project.org/systems/NI-ZR.html) | N. Wang et al. Calphad 31 (2007), 413–421. [DOI](https://doi.org/10.1016/j.calphad.2007.07.001) | [NiZr-07Wan.tdb](https://orchid-project.org/data/databases/sgte-binary/NiZr-07Wan.tdb) |

Коэффициент ⁰L жидкой фазы Cu–Ni дополнительно сопоставлен с [COST 507](https://www.opencalphad.com/databases/CGNA18499ENC_001.pdf), с. 176. Из COST взята только независимая сверка написания параметра. Магнитные параметры взяты из файла SGTE.

## Связь с диссертацией

Входные координаты и навески перенесены из сверки MD_210_data.zip, таблицы source_210, MD_210, steps_300. Значения Миедемы и GRACE и номера соответствуют приложению А. Сверяются старые численные результаты, новых траекторий нет. Ограничения отбора и группа H для другой системы приведены в материалах Al–Ni–Zr. Файлы МД для сплавов, описание потенциала и статьи в данную публикацию не включены.
