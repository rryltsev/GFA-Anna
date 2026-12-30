#!/bin/bash
set -eo pipefail
cd "$(dirname "$(realpath "$0")")/.."
mkdir -p results reports runs logs
source "$HOME/hyff-tial/activate.sh"
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NVIDIA_TF32_OVERRIDE=0
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
secs=$(python -B -c 'import datetime,json,time; print(int(datetime.datetime.fromisoformat(json.load(open("configs/pilot.json"))["stop_at"]).timestamp()-time.time())-30)')
if (( secs <= 0 || secs > 86400 )); then echo "out of budget"; exit 7; fi
case "$1" in
    nve) task=src/tech.py ;;
    screen) task=src/screen.py ;;
    *) exit 2 ;;
esac
exec timeout --kill-after=15s "${secs}s" python -B "$task"
