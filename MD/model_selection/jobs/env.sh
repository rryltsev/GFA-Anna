set -eo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
if [ "$1" = "dpa" ]; then
    source ~/tialzr-v4-local/.venv-cu128/activate-cu128.sh
    export DEVICE=cuda CUDA_VISIBLE_DEVICES=0 DP_TRITON_INFER=2 DP_TF32_INFER=0 DP_AMP_INFER=0 DP_CUDA_INFER=0 DP_COMPILE_INFER=0
    export DP_INTRA_OP_PARALLELISM_THREADS=2 DP_INTER_OP_PARALLELISM_THREADS=1
    export TORCHINDUCTOR_CACHE_DIR=$HOME/.cache/dpa4-wsl/cuda/inductor TRITON_CACHE_DIR=$HOME/.cache/dpa4-wsl/cuda/triton
else
    source ~/hyff-tial/activate.sh
fi
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NVIDIA_TF32_OVERRIDE=0
