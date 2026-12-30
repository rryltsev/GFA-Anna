# Воспроизведение сравнения

Весь тест выполнен локально. Код написан для запуска из корня папки model_selection или TLS_benchmark. Готовые массивы reference и results позволяют пересчитать итоговые таблицы без WSL и без загрузки архивов. Для повторения в новом каталоге скопируйте src, jobs, configs, reference, tests и необходимые журналы, сохраните исходные результаты отдельно. Установленные версии и пути приведены в [inventory.md](inventory.md).

## Пересчёт по готовым данным

В PowerShell с Python, NumPy, pandas, SciPy и Matplotlib из рабочей среды выполните

```powershell
python -B src/cutoffs.py
python -B src/modes.py pair8
python -B src/modes.py pair12
python -B src/modes.py nearest12
python -B src/score.py
python -B src/properties.py
python -B src/figures.py
python -B tests/check_results.py
```

Таблицы scores.csv и frame_errors.csv содержат MAE и RMSE декартовых компонент в эВ/Å. В scores.csv Z=0 означает все элементы, subset=all — все кадры соответствующего источника, unique_ — бинарные данные после устранения повторов. Поля dp обозначают предсказание минус DFT. В modes.csv сохранены ошибки проекций, число случаев с модулем силы DFT ≥0,1 эВ/Å и число ошибок знака среди них. В mode_pair8.csv записаны также ID центра, координата и сила каждой модели. Для смещения координата безразмерна, для закрутки выражена в радианах. У всех проекций единицы эВ/Å.

В pilot_runs.csv и blocks.csv плотность дана в г/см³. T_ASE_K относится к 3N степеням свободы, T_K — к 3N−3. В peaks.csv приведены парциальные пики для трёх ширин сглаживания и пробные координационные числа. Пики Ni50 при σ=0,06 Å использованы в отчёте. Проверка готовности исходного комплекта запускалась отдельно из исходного каталога командами `python -B check.py` и `python -B plan.py`.

## Источники первичных данных

Четыре исходных OUTCAR и два больших архива сохраняются в локальном рабочем каталоге TLS_benchmark/reference. В компактной копии рядом с ТЗ вместо них лежат уже отобранные массивы с силами, координатами, ячейками и идентификаторами. Чтобы построить массивы заново, при необходимости загрузите оригиналы. Скрипт fetch.ps1 сверяет SHA-256 файлов с sources.json.

```powershell
./reference/nomad/fetch.ps1
python -B reference/nomad/extract.py
curl.exe -fL -o reference/2-component.zip "https://zenodo.org/records/10081677/files/2-component.zip?download=1"
curl.exe -fL -o reference/AlCuZrStructures.zip "https://zenodo.org/records/17318436/files/AlCuZrStructures.zip?download=1"
Get-FileHash reference/*.zip -Algorithm MD5
python -B src/select_binary.py
python -B src/select_ternary.py
```

Сверены опубликованные MD5 5b20f675191be85988eaa49211b01060 (Song) и b865924370f4639e15cf23c5b07127fc (Leimeroth). После повторного создания NPZ в другой версии NumPy при отличии байтовых SHA-256 следует сверить все массивы и выполнить предсказания заново. Исходные файлы не меняются.

## Повторные предсказания и пробы на GPU

В новой папке с исходными reference, src, jobs и пустыми configs, results, runs, reports откройте WSL TiAlZr-v4 от tialzr. Пример для Bash рассчитан на уже установленные окружения. Запускайте команды последовательно, чтобы получить независимые замеры скорости. Повторный запуск генерации предсказаний в непустую папку блокируется. В каталоге skills необходим исходный скрипт predict.py из dpa4-wsl.

```bash
set -e
mkdir -p configs results reports runs
bash jobs/verify.sh > runs/verify.log 2>&1
for m in dpa hyff; do
  (source jobs/env.sh "$m"; python src/starts.py "$m") > "runs/$m-starts.log" 2>&1
done
for m in dpa mat-flash mat-pro mat-flash-omat mat-pro-omat; do
  (source jobs/env.sh "$m"; if [ "$m" != dpa ]; then sha256sum ~/.cache/hyff/checkpoints/"$m"/weights.*; fi; python src/speed.py "$m" eager) > "runs/$m-tech.log" 2>&1
done
bash jobs/static.sh
for m in dpa mat-pro-omat; do
  (source jobs/env.sh "$m"; python src/static.py "$m" nomad/cu46zr46al8_all) > "runs/$m-extended.log" 2>&1
done
(source jobs/env.sh dpa; DP_TRITON_INFER=0 python src/inversion.py; python src/inversion.py) > runs/inversion.log 2>&1
(source jobs/env.sh dpa; python src/liquid.py dpa 1 eager CuP2 NiRef Ni50) > runs/dpa-liquid.log 2>&1
for m in mat-flash mat-pro-omat; do
  (source jobs/env.sh "$m"; python src/liquid.py "$m" 1 fast CuP2 NiRef) > "runs/$m-liquid.log" 2>&1
done
(source jobs/env.sh mat-pro-omat; python src/throughput.py mat-pro-omat) > runs/pro-throughput.log 2>&1
```

Скрипты не запускают новые расчёты VASP и стадии r01–r06. Вычисление SHA-256 и сверка порядка кадров обязательны для использования уже сохранённых предсказаний. Молекулярная динамика чувствительна к округлению, сравнивать нужно статистики. Время runs/*-liquid.log включает конкуренцию процессов и контролируемые паузы для замера пропускной способности. Результаты по скорости 1000 атомов брать из отдельной пробы.
