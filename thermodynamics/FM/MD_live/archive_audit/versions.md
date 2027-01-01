# Версии и границы проверки

Исходная рабочая копия GFA-Anna на момент начала аудита — c4db1b385512844f5a85bf4977fccf953254bb9b. В ней отсутствовал контрольный коммит. Он получен в отдельную копию grace_work/snapshot. Проверены r11a и r11b. Состояние рабочей копии до аудита сохранено в grace_work/status.txt. Разница коммитов касается r11b и текущих результатов локальной серии. Для МИАР использована отдельная локальная таблица predictions_wide.csv с SHA-256 в hashes.csv. Исходная глава найдена в корневом manuscript.

## Изменения от локального коммита до 7b7b795f490b36046ffc9e47174520f0f609ac63

```text
M	thermodynamics/FM/MD_live/README.md
A	thermodynamics/FM/MD_live/benchmark_r11b.py
M	thermodynamics/FM/MD_live/production/r10/REF-Ni-1565/r3/check.json
A	thermodynamics/FM/MD_live/production/r10/REF-Ni-1565/r3/done.json
M	thermodynamics/FM/MD_live/production/r10/REF-Ni-1565/r3/hashes.json
A	thermodynamics/FM/MD_live/production/r10/REF-Ni-1565/r3/quality.json
M	thermodynamics/FM/MD_live/production/r10/REF-Ni-1565/r3/thermo.csv
A	thermodynamics/FM/MD_live/production/r10/REF-Zr-1565/r3/check.json
A	thermodynamics/FM/MD_live/production/r10/REF-Zr-1565/r3/hashes.json
A	thermodynamics/FM/MD_live/production/r10/REF-Zr-1565/r3/meta.json
A	thermodynamics/FM/MD_live/production/r10/REF-Zr-1565/r3/thermo.csv
M	thermodynamics/FM/MD_live/production/r10/assets.json
M	thermodynamics/FM/MD_live/production/r10/progress.json
M	thermodynamics/FM/MD_live/production/r10/summary.json
A	thermodynamics/FM/MD_live/r11b/README.md
A	thermodynamics/FM/MD_live/r11b/manifest.json
A	thermodynamics/FM/MD_live/r11b/observations129.csv
```

## Изменения до начала аудита

```text
Локальные изменения зафиксированы до аудита. Подробности в приватном файле grace_work/status.txt.
```
