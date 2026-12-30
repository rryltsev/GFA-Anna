# PCA-Based Data-Driven Alloy Design and Analysis of Bulk Metallic Glasses (BMGs)

**Capstone Project II — Materials Data Science and Informatics**  
Department of Metallurgical and Materials Engineering, NIT Raipur  
Instructor: Dr. Subhas Ganguly

> **In one sentence:** We apply Principal Component Analysis (PCA) to 11 composition-derived descriptors of 586 bulk metallic glass (BMG) alloys, use the resulting component space to map compositional families and their relationship with critical casting diameter (`Dmax`), and shortlist six alloys for further experimental or computational investigation.

![PCA biplot of BMG alloys, descriptors, and critical diameter](figures/fig12_biplot.png)

---

## Contents

1. [Project at a Glance](#1-project-at-a-glance)
2. [Problem Statement](#2-problem-statement)
3. [Repository Structure](#3-repository-structure)
4. [Dataset](#4-dataset)
5. [Methodology](#5-methodology)
6. [Results: Answers to the Seven Questions](#6-results-answers-to-the-seven-questions)
7. [Candidate Alloys for Further Investigation](#7-candidate-alloys-for-further-investigation)
8. [Validation and Robustness](#8-validation-and-robustness)
9. [Figures](#9-figures)
10. [Tables](#10-tables)
11. [Limitations and Next Steps](#11-limitations-and-next-steps)
12. [How to Run](#12-how-to-run)
13. [Reproducibility Notes](#13-reproducibility-notes)
14. [References](#14-references)
15. [Acknowledgements](#15-acknowledgements)

---

## 1. Project at a Glance

| Item | Value |
|---|---|
| Raw dataset | 594 rows × 14 columns |
| Alloys analysed after cleaning | **586** (8 exact duplicates removed) |
| Alloys with a parsed composition | **407** (179 are unnamed but still enter the PCA) |
| Input descriptors | **11** composition-derived descriptors |
| Target variable | `Dmax` — maximum critical casting diameter (mm) |
| High-`Dmax` class | `Dmax ≥ 10 mm`: **83 alloys (14.2%)** |
| Variance captured by PC1 + PC2 | **79.1%** (PC1 66.5%, PC2 12.6%) |
| Components retained | **2** by Kaiser rule and parallel analysis; **4** for ≥90% variance |
| Family separation | Silhouette **0.376** vs **−0.145** for shuffled labels; K-means ARI **0.631** |
| Best cross-validated prediction | Random Forest, first 4 PCs: **R² = 0.304**, **AUC = 0.834** (random 5-fold CV) |
| Leave-one-family-out | **R² ≈ 0**, AUC 0.674–0.725 — no extrapolation to unseen families |
| Candidate shortlist | **6 alloys** in 3 roles: 2 benchmarks, 2 tuning candidates, 2 frontier alloys |

### Key findings

- **One dominant compositional axis.** PC1 alone explains 66.5% of the variance and is a bonding/stiffness/thermal axis: electron density, bulk modulus, melting temperature, fusion enthalpy, electronegativity and work function load positively; thermal expansion, thermal conductivity, heat capacity and atomic-radius character load negatively. It separates Ca/Mg/La-based chemistries (negative PC1) from Fe/Ni/Ti/Pd-based chemistries (positive PC1).
- **A second, smaller size/density axis.** PC2 (12.6%) is dominated by the atomic-radius descriptor (+0.66) and density (+0.42), with metalloid/strong-bonding descriptors at the negative end. It separates La-based alloys (large rare-earth atoms, high PC2) from Fe/B-rich alloys (low PC2).
- **Two dimensions are enough for a map, not for a property model.** PC1 + PC2 give a readable map of composition space, but 20.9% of the variance is discarded. When `log Dmax` is added as a twelfth variable, it loads mainly on **PC4** (0.78), with a secondary contribution on PC2 (0.51). PC4 explains only 4.9% of the variance. The `Dmax` signal is real but weak and lives in low-variance directions.
- **Families cluster, but the best glass formers overlap.** Nine major families form identifiable groups in the score plot; K-means independently selects nine clusters (silhouette 0.611) and agrees strongly with the family labels (ARI 0.631). However, the commercially important Cu-, Zr- and Ti-based families overlap in the central region (PC1 ≈ 0–1, PC2 ≈ 0.5–1.2), where many high-`Dmax` alloys also sit.
- **High `Dmax` has a compositional signature, not a single cause.** High-`Dmax` alloys are enriched in La (+5.9 at.%), Zr (+4.8), Al (+3.7), Mg (+1.6) and Cu (+1.4), and depleted in Fe (−9.3), Ti (−4.4), Ni (−2.2), B (−1.9) and Nb (−1.1) relative to the dataset mean. Al, Ag, Cu and Gd content are the elements most positively associated with `log Dmax`; Si, Nb, Ca and Fe are the most negative.
- **PCA is a screening tool, not a predictor.** Random-forest models reach R² ≈ 0.30 and AUC ≈ 0.82 under random cross-validation, but collapse to R² ≈ 0 and AUC ≈ 0.67–0.73 when an entire family is held out. The descriptors support interpolation within known chemistries, not extrapolation to new ones.

> **Important scope note.** The supplied CSV contains composition-derived descriptors and `Dmax` only. It has **no supercooled-liquid-region width (`ΔTx`)** and **no strength** columns. Those parts of the problem statement cannot be answered from this dataset; the analysis is therefore framed around `Dmax` and explicitly flags the missing properties.

---

## 2. Problem Statement

Bulk metallic glasses are amorphous alloys with high strength, large elastic strain limits and, in some systems, excellent corrosion resistance. Their properties depend strongly on composition and processing, so designing new BMGs is a multivariable materials-design problem.

The capstone asks us to:

1. Construct a standardised data matrix from the supplied BMG dataset.
2. Perform PCA and interpret the scree plot, explained-variance plot, cumulative-variance plot, loading plot, score plot and biplot.
3. Determine whether BMG alloys can be grouped by compositional characteristics and performance.
4. Identify the elements most strongly associated with selected properties.
5. Screen candidate alloys for further experimental or computational validation.

PCA is used here as an **exploratory** tool, not as a direct alloy–property prediction model. The seven questions posed in the problem statement are answered individually in [Section 6](#6-results-answers-to-the-seven-questions); the candidate-selection challenge is addressed in [Section 7](#7-candidate-alloys-for-further-investigation).

---

## 3. Repository Structure

```text
capstone-mdsi/
├── BMG_PCA_Analysis.ipynb              # Full reproducible analysis (31 cells, Parts A–I)
├── BMG_PCA_Capstone_Project.pdf        # Original problem statement
├── BMG_PCA.xlsx - Sheet1.csv           # Raw dataset (594 rows × 14 columns)
├── README.md                           # This report
├── requirements.txt                    # Python dependencies
├── .gitignore
├── figures/                            # 20 publication-quality figures (PNG, 200 dpi)
│   ├── fig01_distributions.png
│   ├── fig02_dmax_distribution.png
│   ├── fig03_correlation_heatmap.png
│   ├── fig04_scaling.png
│   ├── fig05_variance_plots.png
│   ├── fig06_loading_heatmap.png
│   ├── fig07_loading_bars.png
│   ├── fig08_loading_plot.png
│   ├── fig09_score_plots.png
│   ├── fig10_dmax_map.png
│   ├── fig11_score_pc3.png
│   ├── fig12_biplot.png
│   ├── fig13_family_scores.png
│   ├── fig14_kmeans_silhouette.png
│   ├── fig15_element_correlation.png
│   ├── fig16_composition_high_dmax.png
│   ├── fig17_dmax_correlations.png
│   ├── fig18_pc_by_dmax_class.png
│   ├── fig19_candidates.png
│   └── fig20_bootstrap_loadings.png
└── tables/                             # 9 exported analysis tables (CSV)
    ├── variance_table.csv
    ├── loadings.csv
    ├── family_summary.csv
    ├── element_correlations.csv
    ├── element_presence_effect.csv
    ├── shortlist.csv
    ├── validation_results.csv
    ├── bootstrap_loadings.csv
    └── pc_scores_all_alloys.csv
```

The notebook is organised into nine parts:

| Part | Cells | Content |
|---|---|---|
| A | 1–6 | Setup, loading, cleaning, descriptor audit, composition parsing, family assignment |
| B | 7–9 | Distributions, outliers, correlations, Bartlett and KMO tests |
| C | 10–11 | Standardisation, PCA, scree/explained-variance/cumulative plots |
| D | 12 | Loadings, dominant variables, loading plot |
| E | 13–14 | Score plots, `Dmax` map, PC3 views, biplot |
| F | 15–17 | Family grouping, element associations, `Dmax` associations |
| G | 18 | Candidate shortlist |
| H | 19–20 | Regression/classification validation and PCA robustness checks |
| I | 21 | Key-results summary and export of all figures/tables |

---

## 4. Dataset

### 4.1 Source and shape

- **File:** `BMG_PCA.xlsx - Sheet1.csv`
- **Raw shape:** 594 rows × 14 columns
- **After removing 8 exact duplicate rows:** **586 alloys**
- **Columns:** `Alloy_ID`, `Alloy Modified`, 11 descriptors (`CalRadR1`, `E1`, `Phi1`, `nWS1`, `B1`, `Tm1`, `Alpha1`, `Hm1`, `MHc1`, `Ro1`, `k1`), and `Dmax(mm)`.

The dataset is a compilation of BMG compositions from the literature. Each row is one reported alloy/report; the 11 descriptors are composition-derived aggregate quantities, and `Dmax` is the reported maximum critical casting diameter in millimetres.

### 4.2 Descriptor codes

The CSV provides only short codes. The interpretations below are the **working assumptions** used in the notebook; the notebook explicitly marks them `VERIFY`, and they should be checked against the source data dictionary before being treated as physical quantities.

| Code | Working interpretation (to verify) |
|---|---|
| `CalRadR1` | Calculated atomic-radius-type descriptor |
| `E1` | Electronegativity-type descriptor |
| `Phi1` | Miedema work function, φ* (V) |
| `nWS1` | Electron density at the Wigner–Seitz cell boundary, n<sub>ws</sub><sup>1/3</sup> |
| `B1` | Bulk modulus (GPa) |
| `Tm1` | Melting temperature (K) |
| `Alpha1` | Thermal expansion coefficient |
| `Hm1` | Melting/fusion-enthalpy-type descriptor |
| `MHc1` | Molar heat capacity |
| `Ro1` | Density (g/cm³) |
| `k1` | Thermal conductivity (W/m·K) |

Because these are composition-weighted aggregates, they are highly collinear (see [Q3](#q3--which-properties-tend-to-vary-together-and-which-show-opposing-trends)). That collinearity is exactly what PCA is designed to compress.

### 4.3 Target variable: `Dmax`

| Statistic | Value |
|---|---|
| Minimum | 0.2 mm |
| Median | 3.5 mm |
| Mean | 5.16 mm |
| Maximum | 72 mm |
| Skewness (raw) | **4.44** (strongly right-skewed) |
| Skewness (log₁₀) | **−0.11** (approximately symmetric) |
| Alloys with `Dmax ≥ 10 mm` | **83 / 586 (14.2%)** |

`Dmax` is strongly right-skewed, so `log10(Dmax)` is used for plots and correlations; the high/low class is defined on the raw `Dmax` at 10 mm. The main PCA uses the 11 descriptors only; `log Dmax` is kept as a **supplementary variable** and projected into the component space afterwards. A separate check adds `log Dmax` as a twelfth variable to see where it would load.

### 4.4 Cleaning and data-quality audit

| Issue | Count | Action |
|---|---|---|
| Exact duplicates across all 11 descriptors **and** `Dmax` | 8 rows | Removed |
| Repeated `Alloy_ID` values | 3 (591 unique IDs) | IDs are not used as a key; a row index is used instead |
| Rows with descriptors identical to another row (same composition written differently) | 45 rows in 22 groups | Kept; flagged via `n_reports` |
| Groups whose `Dmax` differs by more than 3× between reports | 20 rows in 10 groups | Flagged as `Conflict`; excluded from the candidate shortlist |
| Alloys with no composition string | 179 | Kept in the PCA; labelled `Unnamed`; excluded from composition-based analysis |
| Alloys with a parsed composition | 407 | Normalised to exactly 100 at.% |

**Why the conflicts matter.** The same composition can be reported with very different `Dmax` values because of processing, impurity level, sample size or transcription differences. The most dramatic example is `Pd77Cu6Si17`, which appears twice with 2 mm and 72 mm — a 36× difference. The 72 mm value is the dataset maximum, but it is flagged as a conflict and is **not** used as a benchmark candidate. Similarly, `Zr54Cu46` / `Cu46Zr54` is reported at 50 mm and 2 mm, and `Cu50Zr50` at 25 mm and 3 mm. Treating these as a single "best" value would overstate the evidence.

### 4.5 Composition parsing and BMG families

Alloy names are parsed with a regular expression into element–amount pairs, checked against a fixed element list, and normalised to 100 at.%. For example, `Zr41Ti14Cu12.5Ni10Be22.5` becomes `{Zr: 41, Ti: 14, Cu: 12.5, Ni: 10, Be: 22.5}`. Names that cannot be parsed are left as `Unnamed`.

The **BMG family** is defined as the element with the largest atomic fraction, provided that at least 10 alloys share that majority element; otherwise the alloy is grouped as `Other-based`. This gives nine major families plus `Other-based` and `Unnamed`:

| Family | Alloys |
|---|---|
| Cu-based | 78 |
| Fe-based | 70 |
| Ca-based | 52 |
| La-based | 50 |
| Mg-based | 40 |
| Zr-based | 37 |
| Ni-based | 25 |
| Other-based | 25 |
| Ti-based | 17 |
| Pd-based | 13 |
| Unnamed | 179 |

Family labels are a convenient summary of the dominant chemistry, not a ground-truth physical classification. The `Other-based` group is a catch-all for families with fewer than 10 members (e.g. Y-, Co- and Ag-majority alloys).

---

## 5. Methodology

### 5.1 End-to-end pipeline

```text
Raw CSV
  │
  ├─ Clean names, remove exact duplicates, flag repeated/conflicting reports
  ├─ Parse compositions → at.% → BMG family
  ├─ Audit distributions, outliers, correlations
  ├─ Bartlett test + KMO test (is PCA appropriate?)
  │
  ├─ Standardise the 11 descriptors (mean 0, SD 1)
  ├─ PCA → eigenvalues, explained variance, scores, loadings
  │     ├─ Scree / explained-variance / cumulative-variance plots
  │     ├─ Loading heatmap, loading bars, correlation circle
  │     ├─ Score plots, Dmax map, biplot
  │     └─ Retain 2 PCs for visualization, 4 PCs for PC-space analysis
  │
  ├─ Family analysis: ellipses, silhouette, K-means, Kruskal–Wallis
  ├─ Element analysis: Spearman correlations, presence/absence tests
  ├─ Candidate screening: benchmarks, tuning candidates, frontier alloys
  └─ Validation: regression/classification CV, bootstrap, outlier removal
```

### 5.2 Standardisation

The 11 descriptors span very different ranges (e.g. `Tm1` in the hundreds, `E1` around 1.5). Without scaling, PCA would be dominated by the largest-variance variable. Each descriptor is therefore centred and divided by its standard deviation:

\[
z_{ij} = \frac{x_{ij} - \bar{x}_j}{s_j}
\]

After scaling, every descriptor has mean 0 and standard deviation 1. The effect is shown in [Figure 4](figures/fig04_scaling.png).

### 5.3 Is PCA appropriate?

Two standard checks are run before interpreting components:

- **Bartlett's test of sphericity.** H₀: the descriptors are uncorrelated (PCA would be pointless). Result: χ² = **10,660.6**, df = 55, p < 0.001. H₀ is rejected.
- **Kaiser–Meyer–Olkin (KMO) measure.** Sampling adequacy: **KMO = 0.785**, which is in the "middling to good" range (above the usual 0.6 threshold).

The correlation matrix also contains **22 pairs with |r| > 0.7** and **8 pairs with |r| > 0.9**, confirming that the descriptors share substantial common variance.

### 5.4 PCA and component retention

PCA is fitted on the 586 × 11 standardised matrix. The eigenvalues of the correlation matrix, the percentage of variance per component and the cumulative variance are exported to [`tables/variance_table.csv`](tables/variance_table.csv).

Four retention criteria are compared:

| Criterion | Components retained |
|---|---|
| Kaiser rule (eigenvalue > 1) | 2 |
| Parallel analysis (eigenvalue above the 95th percentile of random data, 300 simulations) | 2 |
| 80% cumulative variance | 3 |
| 90% cumulative variance | 4 |

For visualization and interpretation we use **PC1–PC2** (79.1%). For clustering, nearest-neighbour analysis and candidate screening we use the first **four** components (`K_KEEP = 4`, 92.5%), because the low-variance components still carry information about `Dmax`.

### 5.5 Interpretation tools

- **Loadings** are the eigenvectors (weights) of each descriptor on each component. They are also converted to correlations with the component (`loading × √eigenvalue`) for the correlation circle.
- **Scores** are the coordinates of each alloy in component space.
- **Biplot** overlays scores (alloys) and loadings (descriptor arrows) in the PC1–PC2 plane. `log Dmax` is added as a supplementary arrow using its correlation with each component, scaled by `1/√eigenvalue`.
- **Score plots** are coloured by `log Dmax`, by the high/low `Dmax` class, and by BMG family.
- **Hexbin map** averages `log Dmax` in cells of the PC1–PC2 plane to show where high-`Dmax` alloys concentrate without overplotting.

### 5.6 Family and element analysis

- **Family separation** is quantified with the silhouette score of the family labels in PC space, compared against a shuffled-label null distribution (200 permutations). K-means is run for k = 2…10; the best k is chosen by silhouette, and the agreement with family labels is measured with the adjusted Rand index (ARI).
- **`Dmax` across families** is tested with the Kruskal–Wallis test on `log Dmax`.
- **Element associations** use Spearman correlations between each element's at.% (among the 407 named alloys) and PC1, PC2, PC3 and `log Dmax`. Elements present in fewer than 20 alloys are ignored. Presence/absence effects are tested with Mann–Whitney U on `Dmax`.
- **Composition contrast** compares the mean at.% of high-`Dmax` alloys with the mean of all named alloys.

### 5.7 Candidate screening

The shortlist is deliberately **rule-based and transparent**, not a black-box ranking. Three roles are defined in the first four PCs:

| Role | Rule | Purpose |
|---|---|---|
| **Benchmark (proven leader)** | `Dmax` in the top 5% of the eligible pool; one alloy per family | Anchors with known high performance, used as references for validation |
| **Tuning candidate (strong neighbourhood)** | Own `Dmax < 10 mm`, but the mean `Dmax` of its 7 nearest neighbours in PC space is in the top 10% | Compositions sitting in a "good" region that underperform — possible processing or minor-composition opportunities |
| **Frontier (unusual PC position, high `Dmax`)** | `Dmax ≥ 10 mm` and isolation (mean distance to 7 nearest neighbours) above the 90th percentile | High-performing alloys in unusual chemistry — tests whether the good region can be extended |

The eligible pool excludes alloys with conflicting `Dmax` reports and alloys without a parsed composition (390 alloys). This prevents the shortlist from being driven by a single contradictory literature value or by an uninterpretable row.

### 5.8 Validation and robustness

- **Regression:** Ridge and Random Forest predict `log Dmax` from either the 11 descriptors or the first 4 PCs.
- **Classification:** Logistic regression and Random Forest predict `Dmax ≥ 10 mm`.
- **Cross-validation:** 5-fold random CV (optimistic, because alloys from the same family appear in both train and test) and leave-one-family-out CV (pessimistic but realistic for new chemistry).
- **Bootstrap:** 300 resamples of the alloys, re-running scaling and PCA, to obtain 95% intervals for the explained variance and the PC1/PC2 loadings. Component signs are aligned before comparison.
- **Outlier sensitivity:** remove alloys with any |z| > 3.5 and repeat PCA; compare explained variance and loading direction (cosine similarity).
- **`Dmax` as a variable:** add `log Dmax` as a twelfth variable and inspect its loadings.

---

## 6. Results: Answers to the Seven Questions

### Q1 — What fraction of the variability is captured by PC1 and PC2? Is a two-dimensional representation adequate?

**PC1 explains 66.5% and PC2 explains 12.6%, so the PC1–PC2 plane captures 79.1% of the total variance.** PC3 adds 8.5% (87.6% cumulative) and PC4 adds 4.9% (92.5% cumulative).

| PC | Eigenvalue | Variance (%) | Cumulative (%) |
|---|---|---|---|
| PC1 | 7.328 | 66.507 | 66.507 |
| PC2 | 1.390 | 12.618 | 79.125 |
| PC3 | 0.935 | 8.483 | 87.608 |
| PC4 | 0.541 | 4.909 | 92.517 |
| PC5 | 0.420 | 3.814 | 96.331 |

**Answer.** A two-dimensional representation is **adequate for a coarse exploratory map of composition space**, because one dominant axis plus a secondary size/density axis already separate the major families. It is **not sufficient for property-oriented conclusions**, for three reasons:

1. About 21% of the variance lies outside the plane.
2. The Kaiser rule and parallel analysis retain only two components, but 90% of the variance requires four.
3. When `log Dmax` is included as a twelfth variable, it loads mainly on **PC4** (0.78), with a secondary contribution on PC2 (0.51). The property signal is therefore concentrated in low-variance directions that a 2D plot hides.

We therefore use PC1–PC2 for visualization and the first four PCs (`K_KEEP = 4`) for clustering, nearest-neighbour analysis and candidate screening.

**Evidence:** [Figure 5](figures/fig05_variance_plots.png), [`variance_table.csv`](tables/variance_table.csv).

---

### Q2 — Which elemental concentrations dominate each principal component?

The PCA is fitted on the 11 descriptors, **not directly on element concentrations**, so there are two complementary answers:

1. **Which descriptor-properties dominate each component** — this is what the loadings show.
2. **Which elements track each component** — because every descriptor is a composition-weighted aggregate, we correlate each element's at.% with the component scores (Spearman, named alloys only).

The loading patterns are:

| PC | Variance | Strong positive loadings | Strong negative loadings | Interpretation |
|---|---|---|---|---|
| **PC1** | 66.5% | `nWS1` +0.363, `B1` +0.359, `Hm1` +0.355, `Tm1` +0.346, `E1` +0.345, `Phi1` +0.340 | `k1` −0.280, `MHc1` −0.277, `Alpha1` −0.153, `CalRadR1` −0.139 | **Bonding/stiffness/thermal axis.** High PC1 = high electron density, bulk modulus, melting point, fusion enthalpy, electronegativity and work function; low thermal expansion/conductivity/heat capacity and smaller atomic-radius character. High PC1 is typical of Fe-, Ni-, Ti- and Pd-based alloys; low PC1 of Ca-, Mg- and La-based alloys. |
| **PC2** | 12.6% | `CalRadR1` +0.665, `Ro1` +0.420, `MHc1` +0.391, `Phi1` +0.128, `Tm1` +0.124 | `k1` −0.298, `Alpha1` −0.243, `E1` −0.187, `B1` −0.112 | **Atomic-size/density axis.** High PC2 = large atomic-radius character and high density (La-, Zr-, Al-, Cu-rich); low PC2 = metalloid/strong-bonding, small-atom character (Fe-, B-rich). |
| **PC3** | 8.5% | `Alpha1` +0.861, `Ro1` +0.327, `k1` +0.216, `Phi1` +0.213 | `Hm1` −0.027 (weak); no strong negative loadings | **Thermal-expansion/transport axis**, dominated by `Alpha1`. It is nearly orthogonal to the chemistry gradient and is the main source of the residual structure. |
| **PC4** | 4.9% | `CalRadR1` +0.573, `Alpha1` +0.221, `Tm1` +0.167 | `Ro1` −0.527, `MHc1` −0.435, `k1` −0.264, `Phi1` −0.213 | **Size-versus-density contrast.** This is the component on which `log Dmax` loads most strongly (0.78) when it is included in the PCA. |

The element-level view completes the answer. The strongest Spearman correlations between element content and each component are:

| Component | Elements with positive correlation | Elements with negative correlation |
|---|---|---|
| **PC1** | B +0.68, Fe +0.64, Si +0.55, Nb +0.43, Mo +0.39 | Mg −0.59, Ca −0.58, Zn −0.39, La −0.37, Al −0.33 |
| **PC2** | Al +0.58, La +0.54, Zr +0.40, Ni +0.35, Ag +0.34 | Mg −0.56, Ca −0.54, Fe −0.38, B −0.38, Zn −0.36 |
| **PC3** | P +0.41, Ca +0.37 | Y −0.43, Gd −0.38, B −0.25, Co −0.23, Ni −0.22 |

So PC1 is a **B/Fe/Si/Nb-rich versus Mg/Ca/La-rich** axis, PC2 is an **Al/La/Zr/Ni-rich versus Mg/Ca/Fe/B-rich** axis, and PC3 is a **P/Ca-rich versus Y/Gd/B/Co-rich** axis. These element patterns are consistent with the descriptor loadings above, which is a useful internal check. The correlations are marginal and uncorrected for multiple testing, so they should be read as screening signals rather than independent confirmations.

In terms of family positions in the score plot:

- **PC1 is a transition-metal/refractory character axis.** Fe-based alloys sit at PC1 ≈ +3.5, Ni-based at +2.6, Pd-based at +2.4, Ti-based at +1.1, while Cu- and Zr-based alloys sit near 0.5–0.7 and Ca-, Mg- and La-based alloys sit at −2.3 to −4.5.
- **PC2 is a large-atom/density axis.** La-based alloys have the highest mean PC2 (+1.79), followed by Pd (+1.34), Zr (+1.00) and Mg (−1.06) / Fe (−1.02) / Ca (−1.41) at the low end.
- **The central region (PC1 ≈ 0–1, PC2 ≈ 0.5–1.2)** is occupied by Cu-, Zr- and Ti-based alloys. This is also where many high-`Dmax` alloys sit, which is why the central region matters for alloy design.

Bootstrap resampling (300 replicates) shows that these loadings are stable: the 95% intervals for the largest PC1 loadings are narrow (e.g. `nWS1` 0.358–0.367, `B1` 0.354–0.364), and the PC2 atomic-radius loading is 0.625–0.699. The widest interval is `Alpha1` on PC2 (−0.370 to −0.089), reflecting its smaller and more variable contribution.

**Evidence:** [Figures 6–8](figures/fig06_loading_heatmap.png), [`loadings.csv`](tables/loadings.csv), [`bootstrap_loadings.csv`](tables/bootstrap_loadings.csv).

---

### Q3 — Which properties tend to vary together, and which show opposing trends?

**Properties that vary together.** The descriptors form a tightly correlated "bonding/stiffness/thermal" bundle. The strongest pairs are:

| Pair | Pearson r |
|---|---|
| `B1` – `nWS1` | **0.953** |
| `Hm1` – `Tm1` | **0.951** |
| `Hm1` – `B1` | **0.943** |
| `B1` – `E1` | **0.933** |
| `nWS1` – `E1` | **0.931** |
| `Hm1` – `nWS1` | **0.914** |
| `Tm1` – `nWS1` | **0.912** |
| `nWS1` – `Phi1` | **0.911** |

In total there are 22 pairs with |r| > 0.7. These are the variables that PC1 compresses into a single axis: alloys with high electron density also tend to have high bulk modulus, high melting temperature, high fusion enthalpy, high electronegativity and a high work function.

**Properties that oppose them.** `Alpha1` (thermal expansion), `k1` (thermal conductivity), `MHc1` (heat capacity) and `CalRadR1` (atomic-radius character) load negatively on PC1. In other words, the same axis that raises stiffness and melting temperature tends to lower thermal expansion, thermal transport and atomic-radius character. This is chemically sensible: strongly bonded, close-packed, refractory-like chemistries expand less and conduct heat differently from soft, large-atom, rare-earth-rich chemistries.

**Where `Dmax` sits.** `Dmax` does **not** follow the main bundle:

| Relationship | Spearman ρ | p-value |
|---|---|---|
| `log Dmax` vs PC1 | −0.069 | 0.096 |
| `log Dmax` vs PC2 | **+0.288** | 1.2 × 10⁻¹² |
| `log Dmax` vs PC3 | −0.098 | 0.018 |
| `log Dmax` vs PC4 | +0.083 | 0.045 |
| `log Dmax` vs `CalRadR1` (strongest descriptor) | **+0.251** | 7.2 × 10⁻¹⁰ |
| `log Dmax` vs `Ro1` | +0.125 | 0.0024 |
| `log Dmax` vs `Phi1` | −0.121 | 0.0033 |
| `log Dmax` vs `B1` | −0.111 | 0.0073 |

The strongest single-descriptor association is `CalRadR1` at ρ = +0.251 — statistically significant but weak in absolute terms. PC2 is the only component with a meaningful (still modest) positive association with `Dmax`. This is the central result of the project: **the dominant compositional gradient (PC1) is essentially orthogonal to glass-forming ability as measured by `Dmax`.**

**Evidence:** [Figures 3 and 17](figures/fig03_correlation_heatmap.png), [`loadings.csv`](tables/loadings.csv).

---

### Q4 — Do alloys from the same BMG family form identifiable groups in the score plot?

**Yes — the major families form identifiable, though partially overlapping, groups.** The family means in PC space are:

| Family | n | Mean PC1 | Mean PC2 | Median `Dmax` (mm) | Max `Dmax` (mm) | High-`Dmax` share |
|---|---:|---:|---:|---:|---:|---:|
| Mg-based | 40 | −2.34 | −1.06 | 6.00 | 14 | 17.5% |
| La-based | 50 | −2.51 | +1.79 | 5.00 | 20 | 28.0% |
| Zr-based | 37 | +0.49 | +1.00 | 5.00 | 50 | **35.1%** |
| Cu-based | 78 | +0.68 | +0.58 | 4.00 | 25 | 6.4% |
| Ti-based | 17 | +1.14 | +0.49 | 4.00 | 8 | 0.0% |
| Pd-based | 13 | +2.42 | +1.34 | 4.00 | 72 | 15.4% |
| Fe-based | 70 | +3.53 | −1.02 | 2.75 | 16 | 2.9% |
| Other-based | 25 | +1.50 | −0.10 | 2.50 | 25 | 20.0% |
| Ca-based | 52 | −4.51 | −1.41 | 2.00 | 12 | 11.5% |
| Ni-based | 25 | +2.60 | +0.71 | 2.00 | 3 | 0.0% |

The score plot shows:

- **Ca-based** alloys form a tight cluster at the far negative end of PC1 (≈ −4.5) and low PC2.
- **La-based** alloys form a tight cluster at negative PC1 and the highest PC2 (≈ +1.8), reflecting their large rare-earth atoms.
- **Mg-based** alloys sit at negative PC1 and low PC2, between the Ca and La clusters on PC1 but clearly separated from La on PC2.
- **Fe-based** alloys form a tight, elongated group at high PC1 and low PC2.
- **Ni-, Pd- and Ti-based** alloys occupy the high-PC1 side, with Pd highest on PC2 among them.
- **Cu-, Zr- and Ti-based** alloys overlap in the central region (PC1 ≈ 0–1.2, PC2 ≈ 0.4–1.2). This is the region where high-`Dmax` alloys are concentrated, so the overlap is not a failure of the analysis — it is the economically interesting part of the map.

Quantitatively:

- Silhouette score of the family labels: **0.376 in PC1–PC2** and **0.422 in the first four PCs**, versus **−0.145** for shuffled labels (95th percentile −0.102). The family structure is far stronger than chance.
- K-means selects **k = 9** clusters (silhouette **0.611**) — exactly the number of major named families. The adjusted Rand index between the K-means clusters and the family labels is **0.631** (1 = identical, 0 = random).
- `log Dmax` differs significantly across families: Kruskal–Wallis **H = 74.2, p = 7.1 × 10⁻¹³**.

So family identity is a real and useful organising principle, but it explains only part of the `Dmax` variation: the Zr-based family has the highest high-`Dmax` share (35.1%), while Ni- and Ti-based alloys have none in this dataset — even though Ni-based alloys sit next to Pd-based alloys on PC1 and Ti-based alloys sit near Zr-based alloys on PC1.

**Evidence:** [Figures 13 and 14](figures/fig13_family_scores.png), [`family_summary.csv`](tables/family_summary.csv).

---

### Q5 — Which compositions are associated with high critical casting diameter, a wide supercooled liquid region, or high mechanical strength?

**Only the `Dmax` part can be answered.** The dataset has no `ΔTx` (supercooled liquid region) and no strength column. Any statement about those properties would require additional data; this is stated explicitly in the notebook and in [Section 11](#11-limitations-and-next-steps).

**High-`Dmax` class.** 83 of 586 alloys (14.2%) have `Dmax ≥ 10 mm`. The family-level view is in the table above: Zr-based alloys have the highest share (35.1%), followed by La-based (28.0%), Mg-based (17.5%) and Pd-based (15.4%). Fe-based (2.9%), Ni-based (0%) and Ti-based (0%) are the weakest in this dataset.

**Compositional signature.** Comparing the mean composition of high-`Dmax` alloys with all named alloys:

| Enriched in high-`Dmax` alloys | Δ (at.%) | Depleted in high-`Dmax` alloys | Δ (at.%) |
|---|---:|---|---:|
| La | **+5.91** | Fe | **−9.34** |
| Zr | **+4.75** | Ti | −4.36 |
| Al | **+3.68** | Ni | −2.17 |
| Mg | +1.59 | B | −1.91 |
| Cu | +1.41 | Nb | −1.05 |
| Hf | +1.41 | Ca | −0.95 |
| Zn | +0.88 | Si | −0.88 |
| Co | +0.46 | Pd | −0.56 |

**Element-level associations.** Among the 407 named alloys, Spearman correlations of element content with `log Dmax` are strongest for:

| Positive association | ρ | Negative association | ρ |
|---|---:|---|---:|
| Al | **+0.251** | Si | **−0.229** |
| Ag | +0.189 | Nb | −0.198 |
| Cu | +0.182 | Ca | −0.155 |
| Gd | +0.173 | Fe | −0.154 |

The presence/absence tests agree: alloys containing **Cu, Ag, La, Al or Gd** have significantly higher median `Dmax` (e.g. Gd 7.0 vs 4.0 mm, Cu 5.0 vs 2.5 mm, Ag 5.0 vs 3.25 mm, La 5.0 vs 4.0 mm, Al 5.0 vs 3.0 mm; Mann–Whitney p < 0.001), while alloys containing **Fe, B, Si, Ca or Nb** have lower median `Dmax` (Fe 3.0 vs 4.0 mm, p = 0.007; B 2.5 vs 4.0 mm, p = 0.004; Si 2.5 vs 4.0 mm, p < 0.001; Ca 2.0 vs 4.0 mm, p = 0.002; Nb 2.0 vs 4.0 mm, p < 0.001).

These are **marginal associations, not causal effects**. They are also confounded with family identity: Fe is the majority element of the Fe-based family, which has low `Dmax` overall, so "Fe is negative" partly means "Fe-based alloys are not the best glass formers in this dataset." The p-values are uncorrected for multiple comparisons (22 elements); they are useful for screening, not for confirmatory inference.

**Highest reported `Dmax` values.** The top of the dataset is dominated by a few compositions and by conflicting reports:

| Alloy ID | Composition | Family | `Dmax` (mm) | Note |
|---:|---|---|---:|---|
| 216 | `Pd77Cu6Si17` | Pd-based | **72** | Same composition also reported at 2 mm — conflict, excluded from shortlist |
| 268 | `Zr54Cu46` | Zr-based | **50** | Also reported as `Cu46Zr54` at 2 mm — conflict |
| 565 | *(unnamed)* | Unnamed | 35 | No composition string; cannot be interpreted |
| 289 | `Zr50Cu48Ag2` | Zr-based | 30 | Benchmark candidate |
| 582 | *(unnamed)* | Unnamed | 30 | No composition string |
| 586 | *(unnamed)* | Unnamed | 30 | No composition string |
| 215 | `Pd40Cu30Ni10P20` | Pd-based | 25 | Frontier candidate |
| 248 | `Co50Cr15Mo14C15B6` | Other-based | 25 | High-`Dmax` Fe/Co-based alloy |
| 288 | `Zr48Cu34Pd2Ag8Al8` | Zr-based | 25 | Zr/Cu/Pd/Ag/Al |
| 61 | `Cu50Zr50` | Cu-based | 25 | Also reported at 3 mm — conflict |

**Evidence:** [Figures 9–11 and 15–18](figures/fig09_score_plots.png), [`family_summary.csv`](tables/family_summary.csv), [`element_correlations.csv`](tables/element_correlations.csv), [`element_presence_effect.csv`](tables/element_presence_effect.csv).

---

### Q6 — Can the biplot reveal candidate alloy compositions that merit further investigation?

**Yes, but as hypotheses rather than conclusions.** The biplot overlays alloy scores, descriptor arrows and the supplementary `log Dmax` arrow. Three regions are visible:

1. **The central/upper-right corridor (PC1 ≈ 0–2, PC2 ≈ 0.5–2).** This contains many high-`Dmax` alloys and the arrows for `Ro1`, `Al`-associated size/density character and the `log Dmax` direction. The benchmark `Zr50Cu48Ag2` (30 mm) and the tuning candidates `Cu44Zr44Ag12` and `Cu38Zr46Ag8Al8` sit here.
2. **The Pd-based island (PC1 ≈ 2–4, PC2 ≈ −1.1).** `Pd40Cu30Ni10P20` (25 mm) is far from the main cloud but still high-performing. This is the "frontier" signal: good glass formation is possible outside the central corridor, at the cost of noble-metal content.
3. **The Fe/Ni region (PC1 ≈ 3–4, PC2 ≈ −1).** Dense with alloys but low `Dmax`; the biplot correctly separates this low-performance chemistry from the central corridor.

The `log Dmax` arrow is **short**, which is the visual counterpart of the weak correlations in Q3. The biplot therefore does not support a claim that "moving in direction X guarantees a higher `Dmax`." It supports a weaker and more useful claim: **the central region and the Pd island are worth experimental attention, and the Fe/Ni region is not a priority for `Dmax` improvement in this dataset.**

Candidate selection is formalised in [Section 7](#7-candidate-alloys-for-further-investigation) using three transparent rules (benchmark, tuning, frontier) rather than a visual guess.

**Evidence:** [Figures 12 and 19](figures/fig12_biplot.png), [`shortlist.csv`](tables/shortlist.csv).

---

### Q7 — What are the limitations of PCA for alloy design, and what additional methods or experiments are needed?

**Limitations.** PCA is unsupervised, linear and variance-maximising. It finds directions of high compositional variance, not directions that predict a property. In this dataset the first component explains two-thirds of the variance but is almost uncorrelated with `Dmax`; the property signal sits in PC2 and PC4, which explain 12.6% and 4.9%. Additional limitations specific to this study are:

- The 11 descriptors are composition-derived aggregates, not measured properties; their physical meanings must be verified.
- `Dmax` is processing-dependent, and the literature compilation contains repeated compositions with conflicting values (20 rows in 10 groups).
- 179 of 586 alloys (30.5%) have no composition string and cannot be interpreted chemically, although they still influence the PCA.
- Family labels are derived from the majority element, not from a physical classification.
- `ΔTx` and strength are absent, so the corresponding parts of the problem statement cannot be answered.
- Element correlations are marginal and uncorrected for multiple testing; family confounding is substantial.
- Random cross-validation overstates performance; leave-one-family-out CV shows that the models do not extrapolate to unseen chemistries.

**What the validation shows.** Random-forest regression reaches R² = 0.294 (11 descriptors) and 0.304 (first 4 PCs) under random 5-fold CV, with AUC = 0.818 and 0.834 for the high-`Dmax` class. Under leave-one-family-out CV, R² collapses to −0.001 and −0.014, and AUC falls to 0.674 and 0.725. A model that cannot predict a held-out family is a screening aid, not a design tool.

**What is needed next.**

1. **Add the missing properties:** `ΔTx`, `Tg`, `Tx`, `Tl`, strength, hardness and corrosion data, measured under consistent processing conditions.
2. **Add processing variables:** cooling rate, casting method, sample geometry, impurity levels and atmosphere.
3. **Resolve conflicting reports:** re-check the 10 conflict groups against primary sources, or model the report-level variance explicitly.
4. **Use supervised and probabilistic models:** Gaussian-process regression or Bayesian optimisation for `Dmax`, with group-aware cross-validation and uncertainty estimates.
5. **Engineer physically motivated features:** mixing enthalpy, atomic-size mismatch, configurational entropy, valence-electron concentration and liquidus temperature, rather than only composition-weighted aggregates.
6. **Test nonlinear structure:** UMAP/t-SNE for visualization and manifold-aware clustering, while keeping PCA as the interpretable baseline.
7. **Validate experimentally:** XRD for amorphicity, DSC for `Tg`/`Tx`/`ΔTx`, casting-diameter series for `Dmax`, and mechanical testing for strength/ductility. The six candidates in [Section 7](#7-candidate-alloys-for-further-investigation) are the natural starting point.

**Evidence:** [Figures 18 and 20](figures/fig18_pc_by_dmax_class.png), [`validation_results.csv`](tables/validation_results.csv), [`bootstrap_loadings.csv`](tables/bootstrap_loadings.csv).

---

## 7. Candidate Alloys for Further Investigation

The shortlist is drawn from the 390 named, non-conflicting alloys. It contains six alloys in three roles:

| Role | Alloy ID | Composition (at.%) | Family | `Dmax` (mm) | Neighbours' mean `Dmax` (mm) | Isolation | PC1 | PC2 |
|---|---:|---|---|---:|---:|---:|---:|---:|
| **Benchmark (proven leader)** | 289 | `Zr50Cu48Ag2` | Zr-based | **30.0** | 4.48 | 0.13 | 0.53 | 1.24 |
| **Benchmark (proven leader)** | 247 | `Y36Sc20Al24Co10Ni10` | Other-based | **25.0** | 2.46 | 1.13 | −1.38 | 0.55 |
| **Tuning candidate (strong neighbourhood)** | 63 | `Cu44Zr44Ag12` | Cu-based | 2.0 | **9.54** | 0.17 | 0.36 | 1.14 |
| **Tuning candidate (strong neighbourhood)** | 58 | `Cu38Zr46Ag8Al8` | Zr-based | 3.0 | **12.53** | 0.08 | 0.19 | 0.96 |
| **Frontier (unusual PC position, high `Dmax`)** | 215 | `Pd40Cu30Ni10P20` | Pd-based | **25.0** | 1.79 | **3.15** | 0.80 | −1.07 |
| **Frontier (unusual PC position, high `Dmax`)** | 250 | `Co43Fe20Ta5.5B31.5` | Other-based | **10.0** | 3.06 | 1.12 | **5.20** | −1.88 |

For reference, the median isolation in the dataset is 0.23 and the 90th percentile is 0.51. The tuning candidates were selected because their neighbourhood mean `Dmax` is in the top 10% (threshold ≈ 8 mm), even though their own `Dmax` is below 10 mm.

### 7.1 Why each candidate is on the list

**Benchmark 1 — `Zr50Cu48Ag2` (30 mm, Zr-based).** A proven high-`Dmax` alloy in the central corridor (PC1 0.53, PC2 1.24). It sits in the same region as the Cu/Zr/Ti overlap and provides a realistic anchor for a casting-diameter series. The Zr–Cu–Ag system is a well-known good glass former; this alloy is a sensible positive control.

**Benchmark 2 — `Y36Sc20Al24Co10Ni10` (25 mm, Other-based).** A high-`Dmax` alloy in a less crowded part of the map (PC1 −1.38, PC2 0.55), with a Y/Sc-rich chemistry that is not one of the nine major families. It is a useful test of whether the "good" region extends to rare-earth/Sc-rich compositions.

**Tuning 1 — `Cu44Zr44Ag12` (2 mm, Cu-based).** Its seven nearest neighbours in the first four PCs have a mean `Dmax` of **9.54 mm**, far above its own 2 mm. The composition sits in the central corridor (PC1 0.36, PC2 1.14) and is chemically close to `Zr50Cu48Ag2` and `Cu38Zr46Ag8Al8`. The hypothesis is that the low reported value reflects processing/reporting rather than an intrinsic limit; a controlled casting series would test this directly.

**Tuning 2 — `Cu38Zr46Ag8Al8` (3 mm, Zr-based).** Its neighbours average **12.53 mm**, the strongest neighbourhood signal in the shortlist, and its isolation is only 0.08 — it is deep inside the high-`Dmax` cloud. Of the six, this is the most attractive "underperformer in a good neighbourhood" for a composition/processing re-examination.

**Frontier 1 — `Pd40Cu30Ni10P20` (25 mm, Pd-based).** A high-`Dmax` alloy with **isolation 3.15**, far outside the main cloud (PC1 0.80, PC2 −1.07). It demonstrates that excellent glass formation is possible in a chemically distinct region. The obvious downside is cost: Pd-based alloys are expensive, so this is a specialty/validation candidate rather than a bulk structural one.

**Frontier 2 — `Co43Fe20Ta5.5B31.5` (10 mm, Other-based).** A high-`Dmax` alloy at the extreme positive end of PC1 (5.20) and low PC2 (−1.88), in a region otherwise dominated by low-`Dmax` Fe/Ni alloys. It is the strongest evidence that the Fe/Co side of the map is not uniformly bad, and it is a natural candidate for testing whether the frontier can be pushed further with Ta/B additions.

### 7.2 Recommended validation for the shortlist

| Candidate | First experiment | Why |
|---|---|---|
| `Zr50Cu48Ag2` | XRD + DSC + casting-diameter series | Confirm amorphicity and reproduce the 30 mm claim; establish a positive control |
| `Y36Sc20Al24Co10Ni10` | XRD + DSC + casting series | Test the Y/Sc-rich region; check whether the high `Dmax` is reproducible |
| `Cu44Zr44Ag12` | Casting series at several diameters, XRD | Test whether the 2 mm report is processing-limited; compare with `Zr50Cu48Ag2` |
| `Cu38Zr46Ag8Al8` | Casting series + DSC | Strongest neighbourhood signal; check `ΔTx` and amorphicity |
| `Pd40Cu30Ni10P20` | XRD + DSC + mechanical testing | Confirm the isolated high-`Dmax` region; assess cost/performance |
| `Co43Fe20Ta5.5B31.5` | XRD + DSC + casting series | Test the Fe/Co frontier; vary Ta/B to map the boundary |

The shortlist is a **hypothesis set**, not a ranked "best alloys" list. The roles are deliberately different: benchmarks anchor the high end, tuning candidates test whether the map can rescue underperformers, and frontier candidates test whether the good region can be extended.

---

## 8. Validation and Robustness

### 8.1 Can the descriptors or PCs predict `Dmax`?

Ridge and Random Forest models were trained on either the 11 descriptors or the first 4 PCs, with two cross-validation schemes:

| Input | Validation | Model | R² (`log Dmax`) | AUC (`Dmax ≥ 10 mm`) |
|---|---|---|---:|---:|
| 11 descriptors | 5-fold random CV | Ridge / Logistic | 0.132 | 0.758 |
| 11 descriptors | 5-fold random CV | Random Forest | **0.294** | **0.818** |
| 11 descriptors | Leave-one-family-out | Ridge / Logistic | −1.665 | 0.553 |
| 11 descriptors | Leave-one-family-out | Random Forest | −0.001 | 0.674 |
| First 4 PCs | 5-fold random CV | Ridge / Logistic | 0.081 | 0.701 |
| First 4 PCs | 5-fold random CV | Random Forest | **0.304** | **0.834** |
| First 4 PCs | Leave-one-family-out | Ridge / Logistic | −0.122 | 0.609 |
| First 4 PCs | Leave-one-family-out | Random Forest | −0.014 | 0.725 |

**Reading the table.**

- Under random CV, the Random Forest explains about **30%** of the variance in `log Dmax` and achieves **AUC ≈ 0.82–0.83** for the high-`Dmax` class. That is better than chance but far from a design-grade predictor.
- Under leave-one-family-out CV, R² is **≈ 0 or negative** for every model. A negative R² means the model is worse than predicting the training mean. The AUC remains above 0.5 (0.55–0.73), so some ranking signal survives, but the regression is not transferable to unseen families.
- The first 4 PCs perform essentially as well as the full descriptor set, which is consistent with the high collinearity of the descriptors: most of the information is already in a few components.

**Conclusion.** The descriptors contain a weak, mostly interpolative signal about `Dmax`. PCA is useful for mapping and screening, but it is not a predictive model, and the random-CV numbers should not be presented as evidence that the model can design new alloys.

### 8.2 Is the PCA solution stable?

| Check | Result | Interpretation |
|---|---|---|
| Bootstrap (300 resamples), PC1 variance | **64.9–68.4%** | Stable dominant component |
| Bootstrap, PC2 variance | **11.8–13.5%** | Stable secondary component |
| Bootstrap, PC1 loadings | Narrow 95% intervals (e.g. `nWS1` 0.358–0.367) | Loading pattern is robust |
| Bootstrap, PC2 loadings | `CalRadR1` 0.625–0.699; `Alpha1` −0.370 to −0.089 | Atomic-radius axis is robust; `Alpha1` is the least stable |
| Remove 9 alloys with `abs(z) > 3.5` | PC1 68.1%, PC2 13.4%; cosine similarity 0.9997 / 0.9983 | Outliers do not drive the solution |
| Alloys outside the 95% Hotelling T² ellipse (PC1–PC2) | 3 of 586 | The cloud is well behaved; no small set of points dominates |
| Add `log Dmax` as a 12th variable | PC1 61.0%, PC2 13.2%, PC3 8.1%, PC4 6.5%; `log Dmax` loads **0.78 on PC4**, 0.51 on PC2, −0.34 on PC3 | `Dmax` is a secondary, multi-component signal |

The bootstrap and outlier checks support the interpretation of PC1 and PC2. The `log Dmax` check is the most important robustness result: even when the target is given to the PCA, it does not become a dominant axis. That is strong evidence that composition-derived descriptors alone do not encode glass-forming ability in a simple, low-dimensional way.

**Evidence:** [Figure 20](figures/fig20_bootstrap_loadings.png), [`bootstrap_loadings.csv`](tables/bootstrap_loadings.csv), [`validation_results.csv`](tables/validation_results.csv).

---

## 9. Figures

All figures are 200 dpi PNGs in the [`figures/`](figures) folder. The table below is an index; each figure is shown with its caption afterwards.

| # | File | What it shows | Used in |
|---:|---|---|---|
| 1 | [`fig01_distributions.png`](figures/fig01_distributions.png) | Histograms and KDEs of the 11 descriptors and `log Dmax`, with skewness | Dataset audit |
| 2 | [`fig02_dmax_distribution.png`](figures/fig02_dmax_distribution.png) | Raw `Dmax` vs `log Dmax`; right-skew and the effect of the log transform | Dataset audit |
| 3 | [`fig03_correlation_heatmap.png`](figures/fig03_correlation_heatmap.png) | Correlation matrix of descriptors and `log Dmax` | Q3 |
| 4 | [`fig04_scaling.png`](figures/fig04_scaling.png) | Descriptor ranges before and after standardisation | Methodology |
| 5 | [`fig05_variance_plots.png`](figures/fig05_variance_plots.png) | Scree, explained-variance and cumulative-variance plots with Kaiser, parallel-analysis and 80/90% lines | Q1 |
| 6 | [`fig06_loading_heatmap.png`](figures/fig06_loading_heatmap.png) | Loadings of the first four PCs | Q2 |
| 7 | [`fig07_loading_bars.png`](figures/fig07_loading_bars.png) | PC1 and PC2 loadings as horizontal bars | Q2 |
| 8 | [`fig08_loading_plot.png`](figures/fig08_loading_plot.png) | Correlation circle for PC1–PC2 with the supplementary `log Dmax` arrow | Q2, Q3 |
| 9 | [`fig09_score_plots.png`](figures/fig09_score_plots.png) | Score plots coloured by `log Dmax` and by high/low `Dmax` class | Q4, Q5 |
| 10 | [`fig10_dmax_map.png`](figures/fig10_dmax_map.png) | Hexbin map of mean `log Dmax` across the PC1–PC2 plane | Q5 |
| 11 | [`fig11_score_pc3.png`](figures/fig11_score_pc3.png) | PC1–PC3 and PC2–PC3 score plots coloured by `log Dmax` | Q5 |
| 12 | [`fig12_biplot.png`](figures/fig12_biplot.png) | Biplot of alloys, descriptor arrows and the supplementary `log Dmax` arrow | Q6 |
| 13 | [`fig13_family_scores.png`](figures/fig13_family_scores.png) | Score plot by family with 87% ellipses; `Dmax` boxplots by family | Q4 |
| 14 | [`fig14_kmeans_silhouette.png`](figures/fig14_kmeans_silhouette.png) | K-means silhouette vs number of clusters | Q4 |
| 15 | [`fig15_element_correlation.png`](figures/fig15_element_correlation.png) | Spearman correlations of element content with PC1–PC3 and `log Dmax` | Q5 |
| 16 | [`fig16_composition_high_dmax.png`](figures/fig16_composition_high_dmax.png) | Mean composition of all named alloys vs high-`Dmax` alloys | Q5 |
| 17 | [`fig17_dmax_correlations.png`](figures/fig17_dmax_correlations.png) | Spearman correlations of descriptors and PCs with `log Dmax` | Q3, Q5 |
| 18 | [`fig18_pc_by_dmax_class.png`](figures/fig18_pc_by_dmax_class.png) | PC1–PC4 distributions for high vs low `Dmax`, with Mann–Whitney p-values | Q5, Q7 |
| 19 | [`fig19_candidates.png`](figures/fig19_candidates.png) | Shortlisted alloys in the PC1–PC2 score plot, coloured by role | Section 7 |
| 20 | [`fig20_bootstrap_loadings.png`](figures/fig20_bootstrap_loadings.png) | Bootstrap spread of PC1 and PC2 loadings (300 resamples) | Section 8 |

### Figure 1 — Distributions of descriptors and `log Dmax`

![Figure 1: Distributions of the 11 descriptors and log Dmax](figures/fig01_distributions.png)

*Histograms with KDE for each descriptor and for `log10(Dmax)`. The skewness is printed in each panel. Most descriptors are moderately skewed; `Dmax` is the extreme case.*

### Figure 2 — Raw and log-transformed `Dmax`

![Figure 2: Dmax and log Dmax distributions](figures/fig02_dmax_distribution.png)

*Raw `Dmax` is strongly right-skewed (skew 4.44); `log10(Dmax)` is approximately symmetric (skew −0.11). The log transform is used for plots, correlations and the high/low classification boundary.*

### Figure 3 — Correlation matrix

![Figure 3: Correlation matrix of descriptors and log Dmax](figures/fig03_correlation_heatmap.png)

*Lower-triangle Pearson correlation matrix. The tight block of `B1`, `nWS1`, `E1`, `Hm1`, `Tm1` and `Phi1` is the collinearity that PC1 compresses. `log Dmax` is only weakly correlated with the descriptors.*

### Figure 4 — Effect of standardisation

![Figure 4: Descriptor ranges before and after standardisation](figures/fig04_scaling.png)

*Left: raw descriptors on a symlog axis, showing the very different ranges. Right: after z-scoring, all descriptors are on a comparable scale. Standardisation is essential before PCA.*

### Figure 5 — Scree, explained-variance and cumulative-variance plots

![Figure 5: Scree, explained variance and cumulative variance](figures/fig05_variance_plots.png)

*(a) Scree plot with the Kaiser line at eigenvalue 1 and the 95% parallel-analysis threshold. (b) Variance explained by each component. (c) Cumulative variance with 80% and 90% reference lines. PC1 + PC2 = 79.1%; four PCs are needed for 90%.*

### Figure 6 — Loading heatmap

![Figure 6: Loadings of the first four principal components](figures/fig06_loading_heatmap.png)

*Loadings (eigenvectors) for PC1–PC4. PC1 is the broad bonding/stiffness/thermal axis; PC2 is dominated by `CalRadR1` and `Ro1`; PC3 is dominated by `Alpha1`; PC4 contrasts `CalRadR1` with `Ro1` and `MHc1`.*

### Figure 7 — PC1 and PC2 loading bars

![Figure 7: PC1 and PC2 loadings](figures/fig07_loading_bars.png)

*Horizontal loading bars for PC1 (66.5%) and PC2 (12.6%). Positive loadings are red, negative blue. The sign pattern is easier to read here than in the heatmap.*

### Figure 8 — Correlation circle

![Figure 8: Loading plot for PC1 and PC2](figures/fig08_loading_plot.png)

*Variables plotted by their correlation with PC1 and PC2. Arrows pointing in similar directions vary together; arrows pointing in opposite directions vary oppositely. The red arrow is the supplementary `log Dmax` direction; it is short, showing the weak association.*

### Figure 9 — Score plots

![Figure 9: Score plots coloured by log Dmax and by high/low Dmax](figures/fig09_score_plots.png)

*Left: alloys in PC1–PC2 coloured by `log10(Dmax)`. Right: high-`Dmax` alloys (`≥ 10 mm`, crimson) vs low-`Dmax` alloys (grey). High-`Dmax` alloys concentrate in the central/upper-right region, but there is substantial overlap.*

### Figure 10 — Average `Dmax` across PC space

![Figure 10: Hexbin map of mean log Dmax](figures/fig10_dmax_map.png)

*Hexbin map of the mean `log10(Dmax)` in each cell of the PC1–PC2 plane (cells with at least two alloys). The central corridor shows the highest average, but the map is noisy — consistent with the weak global correlation.*

### Figure 11 — PC3 views

![Figure 11: PC1-PC3 and PC2-PC3 score plots](figures/fig11_score_pc3.png)

*PC1–PC3 and PC2–PC3 score plots coloured by `log10(Dmax)`. PC3 captures residual structure that the 2D PC1–PC2 plot hides; this is why the PC-space analyses retain four components.*

### Figure 12 — Biplot

![Figure 12: PCA biplot](figures/fig12_biplot.png)

*Biplot of alloys (dots, coloured by `log10(Dmax)`), descriptor arrows (blue) and the supplementary `log Dmax` arrow (red). The top six alloys by `Dmax` are labelled; an asterisk marks a composition with conflicting `Dmax` reports. The central corridor, the Pd island and the Fe/Ni region are the three interpretable zones.*

### Figure 13 — Family score plot and `Dmax` by family

![Figure 13: Family score plot and Dmax boxplots](figures/fig13_family_scores.png)

*Left: PC1–PC2 score plot coloured by family, with 87% ellipses. Ca-, La-, Mg- and Fe-based families are tight and well separated; Cu-, Zr- and Ti-based families overlap in the centre. Right: `Dmax` by family on a log axis. Zr-based alloys have the highest high-`Dmax` share; Ni- and Ti-based alloys have none in this dataset.*

### Figure 14 — K-means model selection

![Figure 14: K-means silhouette vs k](figures/fig14_kmeans_silhouette.png)

*Silhouette score vs number of clusters in the first four PCs. The best k is 9 (silhouette 0.611), matching the nine major families; the adjusted Rand index against the family labels is 0.631.*

### Figure 15 — Element correlations

![Figure 15: Element content vs PC scores and log Dmax](figures/fig15_element_correlation.png)

*Spearman correlations between each element's at.% (among named alloys) and PC1, PC2, PC3 and `log Dmax`. Asterisks mark uncorrected p-values: \* p < 0.05, \*\* p < 0.01, \*\*\* p < 0.001. Al, Ag, Cu and Gd are the most positive with `log Dmax`; Si, Nb, Ca and Fe are the most negative.*

### Figure 16 — Composition of high-`Dmax` alloys

![Figure 16: Mean composition of all alloys vs high-Dmax alloys](figures/fig16_composition_high_dmax.png)

*Mean at.% of each element for all named alloys (grey) and for high-`Dmax` alloys (crimson). The high-`Dmax` set is enriched in La, Zr, Al, Mg and Cu and depleted in Fe, Ti, Ni, B and Nb.*

### Figure 17 — Descriptor and PC correlations with `Dmax`

![Figure 17: Spearman correlations with log Dmax](figures/fig17_dmax_correlations.png)

*Left: Spearman ρ between each descriptor and `log Dmax`. Right: Spearman ρ between each PC score and `log Dmax`. The strongest descriptor is `CalRadR1` (ρ = +0.251); PC2 is the only component with a meaningful positive association (ρ = +0.288).*

### Figure 18 — PCs by `Dmax` class

![Figure 18: PC distributions for high vs low Dmax](figures/fig18_pc_by_dmax_class.png)

*PC1–PC4 distributions for high-`Dmax` (`≥ 10 mm`) and low-`Dmax` alloys, with Mann–Whitney p-values. PC2 separates the classes most strongly; PC1 does not.*

### Figure 19 — Shortlisted alloys

![Figure 19: Shortlisted alloys in PC space](figures/fig19_candidates.png)

*The six shortlisted alloys in the PC1–PC2 score plot: benchmarks (gold), tuning candidates (blue) and frontier alloys (green). Background points are all alloys, coloured by `log10(Dmax)`. The tuning candidates sit in the dense high-`Dmax` central region; the Pd frontier alloy is isolated.*

### Figure 20 — Bootstrap loadings

![Figure 20: Bootstrap spread of PC1 and PC2 loadings](figures/fig20_bootstrap_loadings.png)

*Boxplots of 300 bootstrap replicates for the PC1 and PC2 loadings, after sign alignment. Narrow boxes indicate stable loadings; `Alpha1` on PC2 has the widest spread.*

---

## 10. Tables

All tables are CSVs in the [`tables/`](tables) folder. They are the exact exports used in the notebook.

| # | File | Rows | Contents |
|---:|---|---:|---|
| 1 | [`variance_table.csv`](tables/variance_table.csv) | 11 | Eigenvalue, variance (%) and cumulative variance (%) for PC1–PC11 |
| 2 | [`loadings.csv`](tables/loadings.csv) | 11 | Full 11 × 11 loading matrix (eigenvectors) |
| 3 | [`family_summary.csv`](tables/family_summary.csv) | 10 | Family size, mean PC1/PC2, median/max `Dmax`, high-`Dmax` share |
| 4 | [`element_correlations.csv`](tables/element_correlations.csv) | 22 | Element abundance, Spearman r and p vs PC1, PC2, PC3 and `log Dmax` |
| 5 | [`element_presence_effect.csv`](tables/element_presence_effect.csv) | 22 | Presence/absence vs median `Dmax`, high-`Dmax` share and Mann–Whitney p |
| 6 | [`shortlist.csv`](tables/shortlist.csv) | 6 | Candidate role, alloy, family, `Dmax`, neighbour mean, isolation, PC scores, composition |
| 7 | [`validation_results.csv`](tables/validation_results.csv) | 8 | R² and AUC for Ridge/Logistic and Random Forest under random and leave-one-family-out CV |
| 8 | [`bootstrap_loadings.csv`](tables/bootstrap_loadings.csv) | 11 | PC1/PC2 loadings with 2.5% and 97.5% bootstrap bounds |
| 9 | [`pc_scores_all_alloys.csv`](tables/pc_scores_all_alloys.csv) | 586 | Per-alloy PC1–PC4 scores, family, `Dmax`, `log Dmax`, high-`Dmax` flag, conflict flag, T², cluster, neighbourhood statistics |

**Notes on the tables.**

- `pc_scores_all_alloys.csv` is the master per-alloy table. It includes `PC1`–`PC4`, `Dmax`, `logD`, `HighD`, `Named`, `Conflict`, `n_reports`, `T2_12`, `Cluster`, `nb_logD`, `nb_Dmax`, `isolation` and `gap`. Use it to reproduce any score plot or to look up a specific alloy.
- `element_correlations.csv` and `element_presence_effect.csv` are restricted to the 407 named alloys. p-values are uncorrected for multiple comparisons.
- `shortlist.csv` excludes conflicting and unnamed alloys. The `Neighbours' mean Dmax` column is the mean `Dmax` of the seven nearest neighbours in the first four PCs; `Isolation` is the mean distance to those neighbours.
- `bootstrap_loadings.csv` reports the original loading alongside the 2.5% and 97.5% bootstrap percentiles. The bootstrap re-runs scaling and PCA on each resample.

---

## 11. Limitations and Next Steps

### 11.1 Limitations of this analysis

1. **PCA is unsupervised.** It maximises variance in the descriptors, not covariance with `Dmax`. The dominant component can be — and here is — nearly orthogonal to the target.
2. **The descriptors are not measured properties.** They are composition-weighted aggregates, and their exact definitions are marked `VERIFY` in the notebook. The physical interpretation of PC1 and PC2 depends on those definitions being correct.
3. **`Dmax` is processing-dependent.** The dataset mixes reports from different processing routes, sample sizes and impurity levels. The 10 conflict groups show that the same composition can be reported with very different `Dmax`.
4. **A large fraction of the data is unnamed.** 179 of 586 alloys (30.5%) have no composition string. They enter the PCA but cannot contribute to element-level analysis, and they cannot be shortlisted.
5. **Family labels are heuristic.** The majority-element rule is convenient but not a physical classification; `Other-based` is a catch-all, and a family with exactly 10 members is treated differently from one with 9.
6. **The target is incomplete.** `ΔTx`, strength, ductility, hardness and corrosion resistance are absent. The project can only address `Dmax`.
7. **Element correlations are marginal and confounded.** They are not adjusted for family, composition correlations or multiple testing. They are screening signals, not causal effects.
8. **The linear PCA may miss nonlinear structure.** Composition–property landscapes can be curved; PCA would project such structure onto a linear subspace. UMAP/t-SNE or manifold learning could reveal additional grouping, though at the cost of interpretability.
9. **Cross-validation is not a design test.** Random CV overstates performance because alloys from the same family appear in both folds. Leave-one-family-out is more honest, and it shows that the models do not extrapolate.
10. **The shortlist is hypothesis-generating.** The roles are defined by transparent rules, but the rules involve thresholds (top 5%, top 10%, 90th percentile) that were chosen for interpretability, not optimised. A different threshold would produce a different list.

### 11.2 What would strengthen the project

- **Data:** add `ΔTx`, `Tg`, `Tx`, `Tl`, strength/hardness, corrosion data and processing metadata. Even a modest amount of measured `ΔTx` would allow a direct test of the "wide supercooled liquid region" question.
- **Features:** add physically motivated glass-forming indicators — mixing enthalpy, atomic-size mismatch, configurational entropy, valence-electron concentration, electronegativity difference and liquidus temperature — instead of relying only on composition-weighted aggregates.
- **Models:** use Gaussian-process regression or Bayesian optimisation with uncertainty, group-aware CV and multi-objective optimisation (e.g. `Dmax` vs cost vs critical cooling rate).
- **Validation:** XRD for amorphicity, DSC for `Tg`/`Tx`/`ΔTx`, casting-diameter series for `Dmax`, and mechanical testing for strength/ductility. Start with the six candidates in [Section 7](#7-candidate-alloys-for-further-investigation).
- **Reporting:** resolve the 10 conflict groups against primary sources and record the processing route for each `Dmax` value.

### 11.3 What the project demonstrates

Despite these limitations, the analysis demonstrates the central promise of materials informatics: **a large compositional search space can be compressed into a low-dimensional, interpretable map, and that map can generate evidence-based hypotheses.** The PCA separates chemically distinct families, shows that the dominant compositional axis is not the `Dmax` axis, identifies the central Cu/Zr/Ti corridor and the Pd island as high-performing regions, and produces a shortlist that is small enough to test experimentally. That is the appropriate role of PCA in alloy design — narrowing the search space, not replacing experiments.

---

## 12. How to Run

### 12.1 Requirements

- Python 3.10+ (tested with Python 3.13)
- Jupyter Notebook or JupyterLab
- The packages in [`requirements.txt`](requirements.txt)

### 12.2 Setup

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# macOS / Linux
# source .venv/bin/activate

pip install -r requirements.txt
```

### 12.3 Data-file name

The notebook's non-Colab fallback expects the file to be named:

```text
BMG_PCA_xlsx_-_Sheet1.csv
```

The file in this repository is named `BMG_PCA.xlsx - Sheet1.csv`. Either rename/copy it before running:

```powershell
Copy-Item "BMG_PCA.xlsx - Sheet1.csv" "BMG_PCA_xlsx_-_Sheet1.csv"
```

or open the notebook and change `CSV_PATH` in Cell 2 to the actual filename. In Google Colab, the upload dialog accepts the file regardless of its name.

### 12.4 Run

```bash
jupyter notebook BMG_PCA_Analysis.ipynb
```

Run all cells from top to bottom. The notebook will:

1. Load and clean the CSV.
2. Parse compositions and assign families.
3. Produce the EDA, PCA, loading, score, biplot, family, element and candidate figures.
4. Run the cross-validation and bootstrap robustness checks.
5. Write all figures to `figures/` and all tables to `tables/`.
6. Create `BMG_PCA_outputs.zip` containing the figures and tables.

The full run takes a few minutes on a laptop; most of the time is spent in the 300-replicate bootstrap and the Random Forest cross-validation.

### 12.5 Outputs

| Output | Location |
|---|---|
| Figures (20 PNGs, 200 dpi) | [`figures/`](figures) |
| Tables (9 CSVs) | [`tables/`](tables) |
| Combined archive | `BMG_PCA_outputs.zip` (created on run) |

The figures and tables in this repository were produced by the notebook with `RANDOM_STATE = 42`; re-running the notebook should reproduce them (minor floating-point differences may occur across library versions).

---

## 13. Reproducibility Notes

The analysis is controlled by a small number of settings at the top of the notebook:

| Setting | Value | Meaning |
|---|---:|---|
| `RANDOM_STATE` | 42 | Seed for PCA, K-means, Random Forest and bootstrap |
| `HIGH_D` | 10 mm | Threshold for the high-`Dmax` class |
| `MIN_FAMILY` | 10 | Families with fewer alloys are merged into `Other-based` |
| `MIN_ELEMENT` | 20 | Elements present in fewer than 20 alloys are ignored in element analysis |
| `DROP_DUPLICATES` | `True` | Remove rows identical in all 11 descriptors and `Dmax` |
| `CONFLICT_RATIO` | 3 | Same descriptors with `Dmax` values differing by more than 3× are flagged as conflicts |
| `K_KEEP` | 4 | Number of PCs used for clustering, neighbourhood analysis and candidate screening |
| `B` | 300 | Bootstrap replicates |
| Parallel-analysis simulations | 300 | Random-data eigenvalues for the 95% threshold |
| Permutations for silhouette null | 200 | Shuffled-label baseline |
| CV folds | 5 | Random 5-fold and leave-one-family-out |

**Reproducibility caveats.**

- K-means with `n_init=10` and a fixed seed is deterministic on a given scikit-learn version, but the exact cluster labels may differ across major versions. The ARI and silhouette values are the stable quantities.
- The bootstrap uses `numpy.random.default_rng(42)`, so the intervals are reproducible on the same NumPy version.
- `Dmax` values are taken as reported; no attempt is made to correct for processing differences. The conflict flag is a data-quality marker, not a correction.
- The descriptor meanings are working assumptions and should be verified before the physical interpretation is treated as final.

---

## 14. References

1. Jolliffe, I. T. (2002). *Principal Component Analysis* (2nd ed.). Springer.
2. Wold, S., Esbensen, K., & Geladi, P. (1987). Principal component analysis. *Chemometrics and Intelligent Laboratory Systems*, 2(1–3), 37–52.
3. Kaiser, H. F. (1960). The application of electronic computers to factor analysis. *Educational and Psychological Measurement*, 20(1), 141–151.
4. Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika*, 30(2), 179–185.
5. Bartlett, M. S. (1951). The effect of standardization on a chi-square approximation in factor analysis. *Biometrika*, 38(3–4), 337–344.
6. Kaiser, H. F., & Rice, J. (1974). Little Jiffy, Mark IV. *Educational and Psychological Measurement*, 34(1), 111–117.
7. Rousseeuw, P. J. (1987). Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. *Journal of Computational and Applied Mathematics*, 20, 53–65.
8. Hubert, L., & Arabie, P. (1985). Comparing partitions. *Journal of Classification*, 2, 193–218.
9. Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5–32.
10. Pedregosa, F., et al. (2011). Scikit-learn: machine learning in Python. *Journal of Machine Learning Research*, 12, 2825–2830.
11. Harris, C. R., et al. (2020). Array programming with NumPy. *Nature*, 585, 357–362.
12. Virtanen, P., et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods*, 17, 261–272.
13. McKinney, W. (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61.
14. Hunter, J. D. (2007). Matplotlib: a 2D graphics environment. *Computing in Science & Engineering*, 9(3), 90–95.
15. Waskom, M. L. (2021). Seaborn: statistical data visualization. *Journal of Open Source Software*, 6(60), 3021.

---

## 15. Acknowledgements

- Problem statement and dataset: **Capstone Project II**, Materials Data Science and Informatics, Department of Metallurgical and Materials Engineering, NIT Raipur.
- Course instructor: **Dr. Subhas Ganguly**.
- The analysis uses the open-source Python scientific stack (NumPy, pandas, SciPy, scikit-learn, Matplotlib, seaborn).

**Scope and use.** This repository is an academic capstone submission. The dataset is used for coursework; check the original data source for any redistribution restrictions before publishing it publicly. The candidate shortlist is a set of hypotheses for further investigation, not a validated set of alloy designs.
