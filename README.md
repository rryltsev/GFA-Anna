# Диссертация Майоровой • металлические стёкла

**1 января 2027** · [Al–Ni–Zr при 1565 К, четыре модели на девяти составах](thermodynamics/chapter1/umt/al1565/comparison/README.md) · [График](thermodynamics/chapter1/umt/al1565/comparison/figure/AlNiZr_9.svg) · [Проверка чистых Ni и Zr](thermodynamics/chapter1/umt/al1565/review/README.md) · [Продолжение серии на UMT](thermodynamics/chapter1/umt/al1565/series56/README.md)

**1 января 2027** · [Cu–Ni–Zr при 1566 К, все 29 составов и проверка № 681 и 682](thermodynamics/chapter1/umt/series26/final/README.md) · [График четырёх моделей](thermodynamics/chapter1/umt/series26/final/figure/CuNiZr_29.svg) · [Сверка с Miedema Calculator 4.3](thermodynamics/chapter1/audit/Calculator/README.md)

**31 декабря 2026** · [Глава 1 и расчёты UMT](thermodynamics/chapter1/README.md) · [Параметры Ag–Li, Fe–Ge и Na–Tl · CALPHAD 410/427](thermodynamics/chapter1/audit/Remaining/README.md) · [Au–Ga–In, CALPHAD и 242 измерения](thermodynamics/chapter1/audit/AuGaIn/README.md) · [ТЗ и источники](thermodynamics/chapter1/audit/References/README.md) · [CALPHAD для 44 бинарных систем](thermodynamics/chapter1/audit/BinaryCALPHAD/README.md)

[Что сделано за неделю и что делать дальше](docs/HANDOFF.md) · [Перенос на другой компьютер](docs/REPRODUCE.md) · [Архивы расчётов](https://github.com/rryltsev/GFA-Anna/releases/tag/data-2026-12-29)

**Обновление 30 декабря 2026 года** · [Ревизия главы 1, CALPHAD и план МД](thermodynamics/UPDATE-2026-12-30.md) · [§ 2.3.4 по R9, PDF и сборка Word](manuscript/R9/README.md)

Здесь собраны рукописи, исходные таблицы, программы и результаты за 23 декабря 2026 года – 1 января 2027 года. Перед новыми расчётами проверьте [пересечение плана МД с фазовым отбором](thermodynamics/FM/MD_210_phase_review.csv). Из 106 запланированных состояний девять требуют дополнительной проверки Al–Ni–Zr.

| Направление | Рабочие материалы | Состояние |
|---|---|---|
| [Стеклообразующая способность (GFA)](GFA/README.md) | [Результаты главы 2](GFA/chapter2/README.md) · [строгая выборка R9](GFA/GFA_Benchmark/round9/Dmax.csv) · [проверка литературы R10](GFA/GFA_Benchmark/round10/README.md) | 9 из 15 требуемых систем, 120 составов. Полное сечение H15 есть для B–Co–W |
| [Методы прогноза GFA](gfa_r9/README.md) | [Отчёт по R9, § 2.3.4 (DOCX)](gfa_r9/GFA_R9_report_2.3.4.docx) · [Сравнение моделей и выбор двух плавок](gfa_r9/synthesis/README.md) · [как расширить выборку](gfa_r9/extension/README.md) | Четыре серии LIT01–04 завершены. Нужна проверка на новых системах |
| [Термодинамика и CALPHAD](thermodynamics/UPDATE-2026-12-30.md) | [Исходный аудит](thermodynamics/README.md) · [этап 1](thermodynamics/CALPHAD/stage1/README.md) · [приложение А](thermodynamics/appendix_A/README.md) · [Al–Ni–Zr](thermodynamics/CALPHAD/AlNiZr_1565K/README.md) | Сверены 584 строки расплавов по 55 системам. Для первого сравнения Al–Ni–Zr отобрано 75 из 91 состава |
| [План МД для энтальпий](thermodynamics/FM/MD_210/README.md) | [Координаты опытов](thermodynamics/FM/MD_210/tables/source_210.csv) · [обновлённый план](thermodynamics/FM/MD_210/AppA_MD_v2.html) | Разобраны 210 составов. В базовом плане 103 сплава и три чистых эталона |
| [Молекулярная динамика](MD/README.md) | [Выбор потенциала](MD/model_selection/README.md) · [результаты пилота](MD/pilot_24h/reports/final.md) · [план основной серии](MD/design/chains.csv) | Четыре состава, восемь коротких окон. Для выводов о двух состояниях нужны независимые старты и более длинные наблюдения |
| [Рукопись](manuscript/README.md) | [Глава 1](manuscript/Maiorova_chapter_1.docx) · [глава 2](manuscript/Maiorova_chapter_2.docx) · [PDF](manuscript/Maiorova_chapter_2.pdf) · [варианты параграфов](manuscript/sections/) | Сохранены полные главы, авторские варианты и редакционные замечания |

## Начало работы

Для проверки опубликованных таблиц и контрольных сумм достаточно Git и Python 3.11 или новее. Для научных расчётов использовался Python 3.12. На Windows удобно клонировать в каталог с коротким путём, например `C:/work`.

```sh
git clone https://github.com/rryltsev/GFA-Anna.git
cd GFA-Anna
python -I -B tools/check.py --hashes --full
```

Для актуальных данных оставайтесь на `main`. Тег `data-2026-12-29` хранит первую публикацию до дневных дополнений 30 декабря. Архивы этого выпуска подходят для обеих версий.

**При чтении и проверке сводных результатов большие файлы скачивать не требуется.** Для анализа траекторий и полных выходов моделей выберите группу `md`, `gfa` или `all`. Загрузка всех десяти архивов занимает 5,54 ГБ. Скрипт сверяет SHA-256 и распаковывает данные на их рабочие места.

```sh
python -I -B tools/restore.py
python -I -B tools/restore.py all
python -I -B tools/restore.py all --check
```

В [инструкции по переносу](docs/REPRODUCE.md) указано, как восстановить один расчёт, пересобрать приложения к главам и подключить отдельный локальный архив литературы и внешних зависимостей. Веса HyFF и DPA4 для новых запусков устанавливаются отдельно.

## Прежние пути

Каталоги `model_selection` и `pilot_24h` перенесены в [MD](MD/README.md). [Исходная публикация пилота](https://github.com/rryltsev/GFA-Anna/tree/016509d6de254d7aeb6d6e0f078c765d72666458) доступна в истории. Каталог [gfa_r9](gfa_r9/) оставлен по прежнему адресу для сохранения ссылок и встроенных проверок.
