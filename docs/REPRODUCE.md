# Как продолжить на другом компьютере

**Данные от 30 декабря в ветке `main`.** [Инструкции по термодинамике и плану МД](../thermodynamics/UPDATE-2026-12-30.md) и [сборке § 2.3.4](../manuscript/R9/README.md) дополняют исходный комплект. Эти материалы входят в клон Git. Для сверки 56 оригиналов статей предусмотрен отдельный локальный архив `CALPHAD-papers.zip`.

[Состояние исследований](HANDOFF.md) · [Файлы выпуска](https://github.com/rryltsev/GFA-Anna/releases/tag/data-2026-12-29) · [Состав архивов](../data/release.json) · [Контрольные суммы Git](../data/snapshot.sha256)

## 1. Выбор уровня восстановления

| Задача | Нужные материалы | Что можно проверить |
|---|---|---|
| Читать рукописи, изучать таблицы и сравнивать результаты | Клон Git, для проверки Python 3.11+ | Все файлы снимка, ключевые численные выводы, объединённые прогнозы и метрики R9 |
| Пересчитать главы 1 и 2, разобрать ранние эксперименты | Клон, отдельные окружения Python 3.12 | Исходные таблицы, расчётные формулы, отбор и независимые проверки |
| Обработать траектории или проверить полные результаты LIT | Клон и нужная группа из GitHub Releases | Фрагменты траекторий, сетки прогнозов, обученные модели Ward и контрольные суммы |
| Сверять по первичным PDF, получить исходные сторонние материалы и исторические версии файлов | Полный выпуск и перенесённый отдельно локальный ZIP | Рабочая копия с текстами, индексами, внешними наборами и зависимостями |
| Запустить новые МД или обучение | Соответствующая среда, веса и входные файлы | Новый эксперимент с собственным именем, датами и журналом |

Рекомендуется короткий путь к каталогу на локальном диске. Для `all` требуется около 11,1 ГБ помимо клона с учётом кеша и распаковки. Для одновременного хранения ZIP внешних материалов, полной рабочей копии, кеша и клона предусмотрите около 30 ГБ плюс место для окружений и новых результатов.

## 2. Чистая копия

Команды выполняются из корня проекта, кроме явно указанных переходов. Для снимка данного выпуска используйте тег. Для текущей версии оставьте `main`.

```sh
git clone https://github.com/rryltsev/GFA-Anna.git
cd GFA-Anna
python -I -B tools/check.py --hashes --full
git status --short
```

Для возврата к первому снимку без дневных дополнений есть команда `git switch --detach data-2026-12-29`. Для новой работы в Git можно выполнить `git switch -c research-next`. Проверка `--hashes` рассчитана на нетронутый снимок. Ключ `--full` дополнительно запускает [независимые проверки R9](../gfa_r9/check_all.py). Команды не запускают обучение или МД. Выполняйте проверки без `-O`, поскольку многие программы используют `assert`.

## 3. Данные GitHub Releases

[Загрузчик](../tools/restore.py) работает на стандартной библиотеке. Первый вызов показывает архивы и их размеры. Следующие строки иллюстрируют выбор группы или одного архива.

```sh
python -I -B tools/restore.py
python -I -B tools/restore.py MD-Ni_P1
python -I -B tools/restore.py md
python -I -B tools/restore.py gfa
python -I -B tools/restore.py all --check
```

Можно заменить загрузки одной командой `python -I -B tools/restore.py all`. Группа `md` занимает 3,87 ГБ, `gfa` 1,67 ГБ. Десять ZIP содержат 1 809 файлов. Кеш по умолчанию расположен в `.downloads`. Для уже перенесённых ZIP используйте `python -I -B tools/restore.py all --offline --cache ../archives`. Указанный каталог должен содержать архивы под именами из [манифеста](../data/release.json).

При несовпадении размера или SHA-256 программа останавливается, сохраняя имеющиеся данные. Для `--check` достаточно распакованных файлов. Новые данные `runs` и бинарные массивы по умолчанию игнорируются Git. При сохранении нового эксперимента отдельно проверьте состав коммита и приложений выпуска.

После восстановления `gfa` выполните проверку публичной версии четырёх выпусков. Из 1 525 записей исходных описей 1 472 файла совпадают с оригиналами, у 14 файлов удалены локальные пути и служебные ссылки, 39 сторонних файлов доступны в локальном дополнении. Программа проверяет 1 486 опубликованных файлов и отдельно показывает число локальных.

```sh
python -I -B tools/check.py --lit
```

## 4. Главы и работа с таблицами

Примеры рассчитаны на Python 3.12. На Windows PowerShell после создания среды активируйте её командой `.\.venv\Scripts\Activate.ps1`, в Bash используйте `source .venv/bin/activate`. Первая команда ниже создаёт отдельную среду для обеих глав. После активации выполните оставшиеся команды. Оригинальные приложения перезаписывают выходные CSV. Запускайте их в рабочих копиях с новыми именами.

```sh
python -m venv .venv
```

```sh
python -m pip install -r thermodynamics/requirements.txt -r GFA/chapter2/requirements.txt
python -c "import shutil; shutil.copytree('thermodynamics','../ch1-work'); shutil.copytree('GFA/chapter2','../ch2-work')"
python -B ../ch1-work/run.py
python -B ../ch1-work/CALPHAD/centers.py
python -B ../ch2-work/run.py
```

Для главы 1 ожидается `All audit checks passed.`, затем таблица трёх окон с 11 пилотными точками в окне 0,05. Для главы 2 конечная строка `All calculations and checks completed.`. Проверки охватывают 79 тестов коэффициентов, независимый расчёт в SymPy и сопоставление 11 методов в 14 сериях. Рисунки главы 2 строит отдельно `figures.py`, нужны Matplotlib, Pillow и шрифт Liberation Serif.

- [Глава 1](../thermodynamics/README.md) включает [описание CALPHAD](../thermodynamics/CALPHAD/README.md), [очередь источников](../thermodynamics/CALPHAD/queue.csv) и [задания](../thermodynamics/reports/). Оригинальные TDB целиком и полные траектории старых расчётов FM не входили в приложение.
- [Глава 2](../GFA/chapter2/README.md) описывает параметры, входы и дополнительные проверки. Из каталога рабочей копии главы можно выполнить только `python -B strategy/validate.py` и `python -B ch2_audit/verify.py`.

## 5. Ранние проверки GFA и анализ МД

Для этого блока используйте новую активированную среду Python 3.12 с [версиями ранней работы](../GFA/localization/requirements-lock.txt). Они отличаются от версий для глав и R9.

```sh
python -m pip install -r GFA/localization/requirements-lock.txt
cd GFA/localization
python -B verify_results.py
cd ../extended
python -B verify.py
cd ../../MD/model_selection
python -B tests/check_results.py
cd ../..
```

Для [полного пересчёта локализации](../GFA/localization/REPRODUCE.md) и [дополнительных систем](../GFA/extended/README.md) используйте отдельные копии каталогов. Тест выбора потенциала проверяет 221 кадр, семь коротких прогонов и 4 622 проекции по сохранённым данным.

После `restore.py md` в копии MD можно повторить проверку 15 синтетических тестов и аудит первичных траекторий. Скрипт `check.py` пересоздаёт план, `audit.py` обновляет две таблицы. Аудит обходится без GPU и весов.

```sh
python -c "import shutil; shutil.copytree('MD','../MD-work')"
cd ../MD-work
python -B check.py
cd pilot_24h
python -B src/audit.py
```

Контрольный итог для `screen` составляет 36 сегментов, 936 фрагментов, 121 236 кадров с границами сегментов. [Повторный анализ](../MD/pilot_24h/reports/reproduce.md) и [проверка моделей](../MD/model_selection/reports/reproduce.md) описаны отдельно.

Для 23 модульных тестов пилота требуется Linux или WSL с `fcntl`. В исходной среде использовались Python 3.12, NumPy 1.26.4, SciPy 1.17.1, ASE 3.29.0, PyTorch 2.7.1+cu126 и HyFF 1.5.0. В этой среде из `MD/pilot_24h` выполните `python -B -m unittest discover -s tests`. Тесты обходятся без вычисления сил на GPU.

Для реальной МД сверить [хеши и версии HyFF](../MD/pilot_24h/reports/inventory.md) и [DPA4](../MD/model_selection/reports/inventory.md). Для пилота ожидаются `~/hyff-tial/activate.sh` и `~/.cache/hyff/checkpoints/mat-pro-omat/weights.safetensors`. При иной установке скорректировать пути в рабочей копии. Для теста DPA4 в `jobs/verify.sh` переменная `DPA4_SCRIPTS` указывает на каталог с `predict.py` из установленного комплекта DPA4. Веса, исходная WSL и окружения Python в архивы не включены. Срок из `configs/pilot.json` истёк. Порядок подготовки новых опытов приведён в [MD](../MD/README.md).

## 6. Локальное дополнение для сверки с первоисточниками

Для исходных PDF и внешних материалов перенесите отдельно файл `GFA-Anna-external-2026-12-29.zip` (4,38 ГБ, 14 647 файлов). [Размер и SHA-256](../data/external.json) проверяются при открытии. ZIP хранится у владельца проекта. Поместите его рядом с клоном. После `restore.py all` выполните из корня клона одну команду.

```sh
python -I -B tools/restore.py --external ../GFA-Anna-external-2026-12-29.zip --workspace ../GFA-replay
```

Имя `GFA-replay` должно быть свободно. Программа создаст каталог вне клона без `.git`. В нём восстановятся сторонняя литература, текстовые индексы, вспомогательные данные, локальные версии ряда журналов и документов, комплекты Ward, Java и WEKA. В рабочей копии могут встречаться локальные пути и служебные ссылки. Храните её отдельно от публичного репозитория. Для публичной версии из журналов удалены временные ссылки с параметрами доступа, а из текстов и документов — отдельные локальные пути и ссылки на обсуждения. Поэтому контрольные суммы исторических протоколов проверяйте на восстановленных оригиналах. Файл `data/snapshot.sha256` предназначен для опубликованного клона.

Без локального ZIP доступны расчётные результаты, отчёты, [реестр 84 работ](../GFA/GFA_Benchmark/round10/Реестр.csv), [манифест оригиналов](../GFA/GFA_Benchmark/round10/manifest.json), [информация о материалах моделей](../gfa_r9/evidence/materials.md) и ссылки на научные источники. Внутренние ссылки из книг на первичные PDF требуют внешних файлов в исходной структуре.

## 7. Повтор R9 и R10 с дополнительными материалами

Восстановленный `GFA-replay/GFA/GFA_Benchmark` соответствует рабочему каталогу из исходных инструкций. В примере PowerShell используется своя среда для позднего бенчмарка. Перейдите в неё из корня клона следующими командами.

```powershell
Set-Location ../GFA-replay/GFA/GFA_Benchmark
python -I -B literature_models/verify_run.py literature_models/runs/R9/lit01
python -I -B literature_models/verify_run.py literature_models/runs/R9/lit02
python -I -B literature_models/verify_run.py literature_models/runs/R9/lit03
python -I -B literature_models/verify_run.py literature_models/runs/R9/lit04
python -m venv ../.venv
$py = (Resolve-Path ../.venv/Scripts/python.exe).Path
& $py -m pip install -r requirements-benchmark.txt python-docx==1.2.0 xgboost==3.2.0 lightgbm==4.6.0
$env:PYTHONPATH = (Get-Location).Path
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
& $py -B -m round9.w16.verify --dry
& $py -B round10/verify.py
```

В рабочей копии с локальным дополнением проверки исходных LIT01–04 охватывают соответственно 281, 462, 492 и 290 файлов. В ранних командах `local_lib` обозначал пакеты, установленные локально. В примере они устанавливаются в виртуальную среду. Контрольные итоги R9 — 177 проверенных файлов и 453 блока «метод и система». В R10 ожидаются 84 PDF, 810 страниц, 217 визуально сверенных страниц, 754 анализа фаз и 112 сценариев. См. [описание пересборки R10](../GFA/GFA_Benchmark/round10/README.md).

Полное обучение и выпуск документов LIT имеют дополнительные зависимости. Сверьте [LIT01](../GFA/GFA_Benchmark/literature_models/README.md), [LIT02](../GFA/GFA_Benchmark/literature_models/second/README.md), [LIT03](../GFA/GFA_Benchmark/literature_models/third/README.md), [LIT04](../GFA/GFA_Benchmark/literature_models/fourth/README.md) и `environment` соответствующего выпуска. Для вычислений с PyTorch на Windows задайте `LIT_TORCH_ENV` для совместимой среды с PyTorch 2.6.0+cu126. Для сборки отчётов задайте `LIT_RUNTIME` с Python и Node, настройте Artifact Tool и Poppler. Для Ward нужны Corretto 8 и WEKA 3.7.13. Каталоги установленных окружений и `node_modules` между компьютерами не копируются.

После подготовки нового CSV и `literature_models/expanded.json` по [правилам допуска](../gfa_r9/extension/README.md) выполните из того же каталога следующую команду. Замените `expanded_01` и имя файла проверки на новые для каждого прогона.

```powershell
& $py -B ../../gfa_r9/release/expand.py --config literature_models/expanded.json --checked literature_models/checked_01.json --id expanded_01
```

[Порядок сборки](../gfa_r9/release/README.md) включает проверку приёмки, четыре стадии и независимый пересчёт метрик. При переносе проверены ранее полученные результаты. Новое обучение на расширенной экспериментальной панели и новые производственные расчёты МД в эту работу не входили.
