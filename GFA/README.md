# Стеклообразующая способность

[Итоги и ограничения](../docs/HANDOFF.md) · [Воспроизведение](../docs/REPRODUCE.md) · [Рукопись](../manuscript/README.md)

## Как выбрать данные

| Вопрос | Где искать |
|---|---|
| Откуда появились критерии P, W и локализация | [Анализ P](theory/Analiz_P_GFA_Maiorova.docx), [многокомпонентные системы](theory/GFA_multicomponent.docx), [скрининг](theory/GFA_screening.pdf) |
| Можно ли предсказать положение лучшего состава | [Исходный протокол](localization/GFA_Codex_plan.md), [проверка источников](localization/source_check/thesis.md), [отчёт](localization/report.pdf), [дополнительные контроли](extended/Отчёт.md) |
| Как получить таблицы и рисунки главы 2 | [Описание](chapter2/README.md), [входные данные](chapter2/strategy/data/), [метрики](chapter2/ch2_audit/metrics.csv), [исключения](chapter2/ch2_audit/excluded.csv) |
| Как менялись выборка и методы | [Путеводитель](GFA_Benchmark/Путеводитель.md), [история сравнения](GFA_Benchmark/Результаты_продолжения.md), [сводка до R10](GFA_Benchmark/Сводный_отчёт_GFA_Dmax_H15.docx) |
| Какие Dmax приняты | [120 наблюдений R9](GFA_Benchmark/round9/Dmax.csv), [агрегаты по системам](GFA_Benchmark/round9/Системы.csv), [варианты отбора](GFA_Benchmark/round9/Сравнение.csv) |
| Что известно о фазах | [Метод H](GFA_Benchmark/branch_H/H_кристаллические_фазы.pdf), [реестр R10](GFA_Benchmark/round10/Реестр.csv), [аудит R10](GFA_Benchmark/round10/Анализ_84_статей.docx), [книга](GFA_Benchmark/round10/Анализ_статей.xlsx) |
| Какие модели сопоставлены | [Сводка R9](../gfa_r9/README.md), [полный набор прогнозов](../gfa_r9/all_rounds/predictions.csv), [устойчивость](../gfa_r9/synthesis/README.md), [доступность исходников](../gfa_r9/evidence/materials.md) |

**Ключ к таблицам** — идентификатор `obs_id` внутри R9. Сохраняйте обозначение серии и группу первоисточника. В русскоязычных выгрузках встречаются UTF-8 с BOM, разделитель `;` и десятичная запятая. В выходах LIT применяется CSV с точкой. Составы главы 2 в поле `at` даны в ат.% по порядку компонентов в названии тройки. При переходе к фазовым таблицам сверяйте порядок заново.

### Четыре этапа сравнения

| Этап | Код и протокол | Зафиксированный результат |
|---|---|---|
| LIT01 | [Начальный набор моделей](GFA_Benchmark/literature_models/README.md) | [Отчёт](GFA_Benchmark/literature_models/runs/R9/lit01/GFA_LIT01_report.docx) |
| LIT02 | [Вторая очередь](GFA_Benchmark/literature_models/second/README.md) | [Отчёт](GFA_Benchmark/literature_models/runs/R9/lit02/GFA_LIT02_report.docx) |
| LIT03 | [Дополнительные модели и контроли](GFA_Benchmark/literature_models/third/README.md) | [Отчёт](GFA_Benchmark/literature_models/runs/R9/lit03/GFA_LIT03_report.docx) |
| LIT04 | [Адаптация Ward 2018](GFA_Benchmark/literature_models/fourth/README.md) | [Отчёт](GFA_Benchmark/literature_models/runs/R9/lit04/GFA_LIT04_report.docx) · [книга](GFA_Benchmark/literature_models/runs/R9/lit04/GFA_LIT04_results.xlsx) |

Исходные разбиения, метки и таблицы лежат в [runs/R9](GFA_Benchmark/literature_models/runs/R9/). Большие массивы прогнозов и обученные в проекте модели Ward восстанавливаются командой `python -I -B tools/restore.py gfa` из корня репозитория. Материалы подготовительных стадий сохранены в [preparation](preparation/), скрипты сборки документов и книг в каталогах `.chapter`, `.gfa9_book_01a2bb4f`, `.gfa10_book`.

## Как добавить систему

1. Сначала сопоставить [резерв R9](GFA_Benchmark/round9/Резерв.csv), [резерв R10](GFA_Benchmark/round10/Резерв.csv) и [маску исключений](GFA_Benchmark/round8/mining/excluded.txt). Сохранить исключение Cu–Ga–La, B–Co–Ta и систем из маски Landolt. Проверить повторные публикации и источники из обучающих баз.
2. Нужна серия из одного первичного исследования с единым способом получения стержней, как минимум пятью разными составами с численным положительным критическим диаметром полностью аморфного стержня и минимум тремя различимыми парами. Границы, испытанный размер и диаметр следующего кристаллического образца фиксировать отдельно. Сохранить DOI, страницу, таблицу, единицы, способ подтверждения аморфности и причины исключений.
3. Внести проверенные значения по [шаблону](GFA_Benchmark/literature_models/new_data_template.csv). Подготовить накопительный CSV для нового снимка на основе [текущей конфигурации](GFA_Benchmark/literature_models/config.json). По [правилам допуска](../gfa_r9/extension/README.md) согласовать DOI и группы источников, проверить пересечения и явно оформить замены. Диагностический перенос 15 известных составов B–Co–Mo даёт учебную панель из 135 строк. Число принятых систем R9 остаётся равным девяти.
4. Выбрать новое имя снимка и идентификатор запуска. Выполнить [проверку и сборку LIT01–04](../gfa_r9/release/README.md). Сравнить оценки при равном весе систем, равном весе источников и при исключении патента. Для H15 независимо оценить полноту фазовых данных.
5. В [очереди 10](GFA_Benchmark/literature_request/Очередь_10.csv) остались № 27 и 83 для фазовой справки. Порядок работы с исходной литературой описан в [R10](GFA_Benchmark/round10/README.md). В старых отчётах сохранена очередь, действовавшая на момент написания.
