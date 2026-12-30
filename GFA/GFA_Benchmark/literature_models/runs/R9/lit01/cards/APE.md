# APE. AtomicPackingEfficiency

[Первоисточник](https://hackingmaterials.lbl.gov/matminer/matminer.featurizers.composition.html)

Две адаптации matminer без подстановок. Проверены штатные примеры.

Реализация adapted. Проверка reference_pass. Независимость not_applicable.

Minus mean absolute mismatch, distinguish LMF

[Разбор и параметры](physical_sources.md)

| variant   | model_id    |   points |   systems |        C |     hit2 |     mae |
|:----------|:------------|---------:|----------:|---------:|---------:|--------:|
| blocked   | APE_cluster |      120 |         9 | 0.60523  | 0.333333 | 1.34002 |
| blocked   | APE_mean    |      120 |         9 | 0.407075 | 0.111111 | 1.34002 |
| strict    | APE_cluster |      120 |         9 | 0.60523  | 0.333333 | 1.49409 |
| strict    | APE_mean    |      120 |         9 | 0.407075 | 0.111111 | 1.3946  |

Числа строк и ID каждого обучения приведены в fits.csv и отдельных таблицах M13_fits и z23_fits. Для фиксированных весов указаны исходные объёмы. Разбиения strict и blocked независимы от исходных весов.
