# GMR-Net

GMR-Net is a graph-based regression framework for predicting the critical casting diameter (`Dmax`) of bulk metallic glasses from alloy composition. The model combines a chemically informed graph construction strategy, a GATv2-based graph encoder, a Mamba sequence aggregation module, and an XGBoost residual correction stage.

This repository provides the code, data files, trained checkpoints, baseline comparisons, and augmentation scripts used for reproducing the main results and supplementary experiments.

## Repository structure

```text
GMR-Net/
├─ data/
│  ├─ train_data.csv
│  ├─ test_data.csv
│  ├─ mixup_train_data.csv
│  └─ cutmix_train_data.csv
│
├─ src/
│  ├─ __init__.py
│  └─ gmrnet_model.py
│
├─ scripts/
│  ├─ run_main_GMR-Net.py
│  ├─ run_inference_from_checkpoints.py
│  ├─ mix_up_validity_filtered.py
│  └─ cutmix_validity_filtered.py
│
├─ checkpoints/
│  ├─ ours(fullmodel)/
│  ├─ ours_mixup/
│  └─ ours_cutmix/
│ └─ ablation_experiments/
│
├─ baseline_models_comparison/
│  ├─ run_table2_baseline_regressors.py
│  └─ table2_baseline_regressor_results.csv
│
└─ README.md
```

## Main components

### `src/gmrnet_model.py`

This file contains the reusable model and graph-construction utilities:

* element-level feature extraction
* global composition descriptors
* HAGC chemical graph prior
* GATv2 graph encoder
* Mamba aggregation module
* graph-level statistics
* metric calculation
* embedding extraction
* XGBoost residual utility functions

This file does not define project-specific data paths. Experiment paths and hyperparameters are defined in the scripts under `scripts/`.

### `scripts/run_main_GMR-Net.py`

This script trains the main GMR-Net model and then fits residual XGBoost models.

Default behavior:

* reads the Mixup-augmented training set from `data/mixup_train_data.csv`
* reads the test set from `data/test_data.csv`
* trains the GMR-Net neural backbone
* extracts GMR-Net representations
* fits residual XGBoost models with multiple random seeds
* saves predictions, checkpoints, and metric summaries

### `scripts/run_inference_from_checkpoints.py`

This script reproduces test-set predictions from existing checkpoints. It does not retrain the neural network or XGBoost models.

It rebuilds the graph representation using the same training CSV, loads the pretrained GMR-Net checkpoint, loads residual XGBoost checkpoint files, and evaluates the test set.

### `scripts/mix_up_validity_filtered.py`

This script generates the validity-filtered Mixup training set. It creates synthetic composition samples from the original training set and applies validity constraints based only on the original training data.

The main checks include:

* non-negative composition fractions
* normalized composition sum
* nonzero element count not exceeding the original training-set maximum
* composition entropy not exceeding the original training-set maximum
* generated `Dmax` value within the original training-set target range

The output is a combined training file containing the original training samples and the newly generated Mixup samples.

### `scripts/cutmix_validity_filtered.py`

This script generates the validity-filtered CutMix/local-composition-mix training set. It uses local composition similarity to select parent samples and applies the same type of validity filtering as the Mixup script.

## Data files

The default data directory contains:

```text
data/train_data.csv
data/test_data.csv
data/mixup_train_data.csv
data/cutmix_train_data.csv
```

Typical usage:

* `train_data.csv`: original training set
* `test_data.csv`: original test set
* `mixup_train_data.csv`: original training set plus validity-filtered Mixup samples
* `cutmix_train_data.csv`: original training set plus validity-filtered CutMix samples

All composition features are stored as element columns. The target column is:

```text
Dmax
```

Index-like columns such as `index`, `Index`, `ID`, and `id` are ignored during feature construction.

## Environment

The code was developed for Python 3.10 or later with CUDA-enabled PyTorch.

Core dependencies include:

```text
numpy
pandas
scikit-learn
scipy
tqdm
torch
torch-geometric
pymatgen
xgboost
mamba-ssm
causal-conv1d
```

Baseline comparison scripts additionally require:

```text
lightgbm
catboost
```

A typical installation command is:

```bash
pip install numpy pandas scikit-learn scipy tqdm pymatgen xgboost lightgbm catboost
pip install torch torch-geometric
pip install mamba-ssm causal-conv1d
```

The exact PyTorch and PyTorch Geometric installation commands may depend on the local CUDA version.

## Reproduce the main Mixup result from checkpoints

To reproduce the reported Mixup-based model from saved checkpoints, run:

```bash
python scripts/run_inference_from_checkpoints.py
```

By default, the script uses:

```text
data/mixup_train_data.csv
data/test_data.csv
checkpoints/ours_mixup/best_model.pth
checkpoints/ours_mixup/xgb_residual_seed{}.json
```

The output is saved to:

```text
results/main_results/reproduced_from_checkpoints/
```

Main output files include:

```text
xgb_seed_runs.csv
xgb_seed_sweep_summary.csv
xgb_seed_sweep_summary.json
predictions_residual_stacking_seed*.csv
predictions_residual_stacking_best_by_r2.csv
```

## Train the main model from scratch

To train GMR-Net and the residual XGBoost stage from scratch, run:

```bash
python scripts/run_main_GMR-Net.py
```

Default outputs are saved to:

```text
results/main_results/
results/checkpoints/
```

The default training script uses:

```text
data/mixup_train_data.csv
data/test_data.csv
```

To train with another training file, for example the original training set or the CutMix training set, use:

```bash
python scripts/run_main_GMR-Net.py --train-csv data/train_data.csv
```

or:

```bash
python scripts/run_main_GMR-Net.py --train-csv data/cutmix_train_data.csv
```

## Generate validity-filtered Mixup data

Run:

```bash
python scripts/mix_up_validity_filtered.py
```

The script reads the original training data and writes a new Mixup-augmented training set.

If needed, edit the path variables near the top of the script before running:

```python
TRAIN_CSV = "../data/train_data.csv"
OUT_CSV = "mixup/mixup_train_data.csv"
```

## Generate validity-filtered CutMix data

Run:

```bash
python scripts/cutmix_validity_filtered.py
```

If needed, edit the path variables near the top of the script before running:

```python
TRAIN_PATH = "../data/train_data.csv"
SAVE_PATH = "cutmix/cutmix_train_data.csv"
```

## Table 2 baseline model comparison

The baseline regressors used for Table 2 are located in:

```text
baseline_models_comparison/run_table2_baseline_regressors.py
```

The compared models include:

* KNN
* Random Forest
* GBDT
* XGBoost
* LightGBM
* CatBoost

Run:

```bash
cd baseline_models_comparison
python run_table2_baseline_regressors.py
```

The result file is:

```text
table2_baseline_regressor_results.csv
```

## Checkpoints

The `checkpoints/` directory contains saved GMR-Net and residual XGBoost models for different settings:

```text
checkpoints/ours(fullmodel)/
checkpoints/ours_mixup/
checkpoints/ours_cutmix/
```

Each checkpoint folder may include:

```text
best_model.pth
xgb_residual_seed*.json
predictions_residual_stacking_seed*.csv
xgb_seed_sweep_summary.json
xgb_seed_sweep_metrics.csv
```

The `best_model.pth` file stores the trained GMR-Net neural backbone. The `xgb_residual_seed*.json` files store residual XGBoost models.

## Notes on augmentation and generalization

The Mixup and CutMix samples are used as training regularization samples. They should not be interpreted as experimentally validated alloy compositions.

The validity-filtering scripts constrain generated samples using only statistics derived from the original training set. These checks reduce the risk of producing physically unreasonable synthetic samples, but they do not fully eliminate broader distributional-proximity issues. For reviewer-response purposes, an exact overlap check between synthetic Mixup samples and the original test set can be provided separately if needed.

## Output metrics

The main reported regression metrics are:

* coefficient of determination: `R2`
* mean squared error: `MSE`
* root mean squared error: `RMSE`
* mean absolute error: `MAE`

For multi-seed residual XGBoost experiments, the summary files report mean performance and best performance by different criteria.

## Citation

If this repository is used in academic work, please cite the corresponding manuscript:

```text
Predicting glass-forming ability by fusing local topology and global compositional dependencies.
```

## License

Please refer to the license statement of the accompanying manuscript or repository release.
::: 
