source jobs/env.sh dpa
base=$HOME/tialzr-v4-local
skill=${DPA4_SCRIPTS:?Set DPA4_SCRIPTS to the directory containing predict.py}
cat "$base/runs/gpu-cu128/selection/pretrained-acceptance.json"
python src/probe.py make
DP_TRITON_INFER=0 python "$skill/predict.py" "$base/base.pt" configs/probes.extxyz results/eager.json
python "$skill/predict.py" "$base/runs/gpu-cu128/base.pt2" configs/probes.extxyz results/triton.json
python src/probe.py check
