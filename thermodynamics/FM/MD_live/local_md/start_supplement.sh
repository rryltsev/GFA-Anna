#!/bin/bash
set -eu
cd "$(dirname "$0")"
source "$HOME/gfa-anna-md/grace/bin/activate"
export GRACE_CACHE="$HOME/gfa-anna-md/cache" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
exec python -IBu supplement.py "$@"
