# Cross-Release Scale Drift and Acquisition Dominance in Glioblastoma Radiomics

![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.3%2B-orange)
![License](https://img.shields.io/badge/license-MIT-green)
![UPENN-GBM](https://img.shields.io/badge/UPENN--GBM-599%20%28256%20MGMT%29-lightgrey)
![TCGA-GBM](https://img.shields.io/badge/TCGA--GBM-102%20%2863%20MGMT%29-lightgrey)

**CaPTk radiomic feature tables from different public releases sit on incompatible scales—98.3% of semantically matched features fail cross-cohort distribution checks on raw values, and within-cohort z-scoring recovers 61.5% (GLCM median KS *D*: 0.996 → 0.132).** Applying a leakage-free audit to MGMT promoter methylation in UPENN-GBM and TCGA-GBM shows that the same 1,728 features strongly encode MRI scanner model (**AUC 0.879**, pre-registered control; field strength **0.955** as secondary) while predicting MGMT status at chance (**radiomic AUC 0.445–0.469, clinical-only 0.561, all at chance**), and that pre-split feature selection artificially inflates MGMT AUC by **+0.225** (rounded means differ by 0.226).

This repository documents the failed gates, the statistical checks that closed each question, and an external validation cohort reported honestly as **underpowered** rather than overclaimed as a replication.

**Contents**
[Key findings](#key-findings) ·
[Data](#data) ·
[Pipeline](#pipeline) ·
[Results](#results) ·
[Methodological choices](#methodological-choices) ·
[Limitations](#limitations) ·
[Data access & licensing](#data-access--licensing) ·
[How to run](#how-to-run) ·
[References](#references)

---

## Key findings

| | Result |
|---|---|
| Primary methodological finding | **8 / 462 (1.7%)** match on raw scale → **284 / 462 (61.5%)** after within-cohort z-scoring |
| GLCM median KS *D* | **0.996** (raw) → **0.132** (z-scored); NGTDM remains worst (**0.298**) |
| Scanner model control (`TrioTim` vs. other, *n* = 599) | **AUC 0.879** (NB 95% CI `[0.835, 0.924]`) |
| MGMT internal CV (*n* = 256) | Radiomics **0.445–0.469**, ComBat **0.465–0.488**, clinical **0.561** (all chance) |
| Leakage optimism (`SelectKBest` before CV) | **+0.225** (NB 95% CI `[+0.122, +0.328]`, *p* = 0.0001) |
| External validation (TCGA-GBM, *n* = 63) | **Inconclusive / underpowered** (AUC **0.475–0.548**; Gate 2 floor **0.641**) |

1. **Cross-release scale shift is the core finding.** Combining UPENN-GBM (2021–22) and TCGA-GBM (2017) CaPTk tables naively fails completely—exact column matching finds zero shared names, and 98.3% of semantically mapped pairs fail raw distribution alignment.
2. **Acquisition dominates the feature space without being tied to biology.** The same 1,728 features separate MRI scanners easily (`AUC 0.879`) and collapse to chance (`0.821 → 0.433`) after in-fold ComBat, yet never predict MGMT above chance.
3. **External validation is reported as inconclusive, not a replication.** With *n* = 63 binary MGMT labels, the minimum detectable AUC is `0.641`. Even with full restricted access to all 135 subjects in `BRATS-TCGA-GBM`, the floor only drops to `~0.623`.

### Chain of reasoning

Each step was gated before moving forward. The diagram shows the sequence of checks and the exact evidence that closed (or constrained) each claim.

```mermaid
flowchart TD
    S["Start: Can UPENN-GBM radiomics<br/>predict MGMT and transfer to TCGA-GBM?"]
    G1{"Gate 1: Do raw CaPTk<br/>feature scales match?"}
    G1Z{"Does within-cohort<br/>z-scoring rescue alignment?"}
    Q1{"Do features carry<br/>any MGMT signal in UPENN?"}
    Q2{"Is the pipeline broken,<br/>or is signal absent?"}
    Q3{"Does ComBat or leakage<br/>change the conclusion?"}
    G2{"Gate 2: Is TCGA-GBM (n=63)<br/>powered to validate MGMT?"}
    R["External result: INCONCLUSIVE<br/>AUC 0.475-0.548, floor 0.641<br/>(not a null replication)"]

    S --> G1
    G1 -->|"No (FAIL). Only 8/462 pass raw KS D < 0.20<br/>GLCM median D = 0.996"| G1Z
    G1Z -->|"Yes (Partial). 284/462 pass<br/>GLCM D = 0.132, NGTDM D = 0.298"| Q1
    Q1 -->|"No. Clinical 0.561, shape 0.469,<br/>full radiomics 0.445-0.456 (all chance)"| Q2
    Q2 -->|"Pipeline works. Scanner AUC = 0.879<br/>(n=599), field strength = 0.955"| Q3
    Q3 -->|"ComBat kills scanner (0.821 to 0.433)<br/>but MGMT stays at 0.488. Leakage adds +0.225"| G2
    G2 -->|"No. Min detectable AUC = 0.641<br/>(full 135-case release = 0.623)"| R

    style S fill:#e0f2fe,stroke:#0369a1,color:#0c4a6e
    style G1 fill:#fee2e2,stroke:#b91c1c,color:#7f1d1d
    style G1Z fill:#d1fae5,stroke:#047857,color:#064e3b
    style R fill:#fef3c7,stroke:#b45309,color:#78350f
```

---

## Data

| Dataset | Content used | *n* (Total / Binary MGMT) | MGMT Assay / Source |
| --- | --- | --- | --- |
| **UPENN-GBM** | 12 structural MRI `automaticsegm` CSVs (T1, T1GD, T2, FLAIR × ED, ET, NC), clinical & acquisition metadata | 599 / **256** (108 M, 148 U; 42.2%) | Clinical molecular assay (pyrosequencing / MSP) |
| **TCGA-GBM Radiomics** | `TCGA_GBM_radiomicFeatures.csv` (`BRATS-TCGA-GBM` open-access release) | 102 / **63** (27 M, 36 U; 42.9%) | `MGMT-STP27` on DNA methylation array (Ceccarelli et al., 2016) |
| **Ceccarelli et al. (2016) Table S1** | `S1A. TCGA discovery dataset` (`NIHMS746836-supplement-8.xlsx`) | 1,122 pan-glioma (606 GBM) | Source of TCGA-GBM MGMT calls |

---

## Pipeline

```mermaid
flowchart TD
    A["UPENN-GBM (12 CSVs)<br/>599 subjects x 1,728 features"]
    B["Clinical + Acquisition<br/>256 binary MGMT, TrioTim vs Other"]
    C["TCGA-GBM (Bakas 2017)<br/>102 subjects, 462 mapped pairs"]
    D["Ceccarelli Table S1A<br/>63 matched binary MGMT"]

    A --> M["Master Table<br/>599 x 1,744"]
    B --> M
    C --> G1["Gate 1: KS Drift Audit<br/>Raw 8/462 -> Z-scored 284/462"]
    A --> G1

    M --> CV["Repeated 5x5 Stratified CV (25 folds)<br/>Nadeau-Bengio t(24) CIs"]
    CV --> P["In-fold sklearn.pipeline<br/>Imputer -> VarThresh -> Scaler -> Model"]
    P --> L["4-Rung Ladder + Controls<br/>Clinical, Shape, Raw, ComBat, Scanner"]
    P --> LK["Leakage Demo<br/>SelectKBest pre-split vs in-fold"]

    G1 --> EXT["Transductive External Test<br/>284 z-aligned features"]
    M --> EXT
    D --> EXT
    EXT --> OUT["Single evaluation on TCGA-GBM (n=63)<br/>AUC 0.475-0.548 | Gate 2 floor 0.641"]

    style G1 fill:#fef3c7,stroke:#b45309,color:#78350f
    style LK fill:#fee2e2,stroke:#b91c1c,color:#7f1d1d
    style EXT fill:#7f1d1d,stroke:#f87171,color:#fef2f2
    style OUT fill:#f3e8ff,stroke:#7e22ce,color:#3b0764
```

### Feature attrition (cross-release alignment)

```mermaid
flowchart LR
    A["1,728<br/>UPENN-GBM<br/>structural features"]
    B["0<br/>exact column-name<br/>matches in TCGA"]
    C["462<br/>hand-built semantic<br/>candidate pairs"]
    D["8 (1.7%)<br/>pass raw<br/>KS D < 0.20"]
    E["284 (61.5%)<br/>pass z-scored<br/>KS D < 0.20"]

    A --> B
    A --> C --> D --> E
    style B fill:#fee2e2,stroke:#b91c1c,color:#7f1d1d
    style D fill:#fef3c7,stroke:#b45309,color:#78350f
    style E fill:#dcfce7,stroke:#15803d,color:#14532d
```

---

## Results

### 1. Cross-release feature drift (Gate 1)

Raw vs. within-cohort z-scored Kolmogorov–Smirnov *D* statistics across all 462 semantically matched pairs (`UPENN-GBM automaticsegm` vs. `TCGA-GBM Bakas 2017`):

| Feature Family | Matched Pairs | Raw Median *D* | Raw Pass (*D* < 0.20) | Z-Scored Median *D* | Z-Scored Pass (*D* < 0.20) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **shape** | 6 | 0.266 | 2 | **0.101** | **6 / 6** |
| **texture_glcm** | 60 | 0.996 | 0 | **0.132** | **48 / 60** |
| **texture_glszm** | 156 | 0.982 | 1 | **0.161** | **93 / 156** |
| **texture_glrlm** | 120 | 0.970 | 1 | **0.178** | **77 / 120** |
| **first_order** | 60 | 0.514 | 2 | **0.185** | **32 / 60** |
| **texture_ngtdm** | 60 | 0.911 | 2 | **0.298** | **28 / 60** |
| **Total** | **462** | — | **8 (1.7%)** | — | **284 (61.5%)** |

*Note on discretization:* UPENN-GBM column names explicitly encode `Bins-16_Radius-1` (confirmed in `fe_params_UPENN-GBM_CaPTk.csv`), whereas the 2017 TCGA-GBM feature table does not encode bin count. Within-cohort z-scoring removes **scale differences**, not **bin-count or voxel-spacing differences**—which may explain why neighborhood-based **NGTDM** features show the largest residual drift (*D* = 0.298).

### 2. Internal audit: UPENN-GBM (repeated 5×5 stratified CV)

All preprocessing (`SimpleImputer(strategy="median")` → `VarianceThreshold(0.0)` → `StandardScaler()`, plus in-fold Empirical Bayes ComBat for rung `(d)`) is fitted strictly on each training fold. Confidence intervals and paired *t*-tests use the **Nadeau–Bengio (2003)** correction with the **`t(24)` critical value** rather than the normal approximation (`z`), reflecting the 25 folds of repeated 5×5 CV.

| Experiment / Target | Cohort *n* | Features | Model | Mean AUC | SD | NB 95% CI (*t*(24)) | vs. 0.50 |
| --- | ---: | ---: | --- | ---: | ---: | ---: | --- |
| **(a) Clinical-only** (Age, Sex, KPS) | 256 | 3 | L2 LogReg | **0.561** | 0.059 | [0.496, 0.627] | chance |
| **(b) Shape/Volume-only** | 256 | 63 | L2 LogReg | **0.469** | 0.078 | [0.383, 0.555] | chance |
| **(c1) Full Radiomics (raw)** | 256 | 1,728 | L2 LogReg | **0.456** | 0.054 | [0.396, 0.516] | chance |
| **(c2) Full Radiomics (raw)** | 256 | 1,728 | L1 LASSO | **0.445** | 0.061 | [0.377, 0.513] | chance |
| **(c3) Full Radiomics (raw)** | 256 | 1,728 | Random Forest | **0.452** | 0.086 | [0.357, 0.548] | chance |
| **(d1) Full Radiomics + ComBat** | 256 | 1,728 | L2 LogReg | **0.488** | 0.053 | [0.430, 0.547] | chance |
| **(d2) Full Radiomics + ComBat** | 256 | 1,728 | L1 LASSO | **0.465** | 0.060 | [0.398, 0.531] | chance |
| **Control — Scanner Model** (`TrioTim` vs. other, 22.9%) | 599 | 1,728 | L2 LogReg | **0.879** | 0.040 | [0.835, 0.924] | above |
| **Secondary — Field Strength** (`3.0T` vs. `1.5T`, 12.0%) | 599 | 1,728 | L2 LogReg | **0.955** | 0.025 | [0.927, 0.983] | above |
| **Sanity Check — Scanner Pred (raw, MGMT subset)** | 256 | 1,728 | L2 LogReg | **0.821** | 0.061 | [0.753, 0.888] | above |
| **Sanity Check — Scanner Pred (after ComBat)** | 256 | 1,728 | L2 LogReg | **0.433** | 0.102 | [0.320, 0.546] | chance |

**Notes on the ladder.** `KPS` is recorded as `Not Available` for 203 of 256 subjects (79.3%); it was retained in the 3-feature clinical matrix but is near-constant after median imputation, making clinical-only effectively Age + Sex. Rung `(d)` applies single-step Empirical Bayes location/scale ComBat (`TrioTim` vs. other) fitted strictly inside each training fold with **no `MGMT` covariate**.

**Why scanner AUC is `0.879` in one row and `0.821` in another:** Both are correct and reflect different cohorts—`0.879` is on the full acquisition cohort (*n* = 599), while `0.821` is the pre-harmonization baseline on the smaller MGMT-labeled subset (*n* = 256).

**Dimensionality and harmonization under the null:** As feature count increases from **63** (shape, `0.469`) to **1,728** (full radiomics, `0.445–0.456`), mean AUC drifts *further below* `0.50`—the expected signature of fitting training noise when *p* ≫ *n*. ComBat independently confirms this: it collapses scanner predictability from **0.821** to **0.433** (Δ = **−0.388**, `[−0.476, −0.299]`, *p* < 0.0001) and nudges L2 MGMT AUC **toward 0.50 from below** (**0.456 → 0.488**, Δ = **+0.033**, `[+0.008, +0.057]`, *p* = 0.0108) without clearing chance.

### Scanner / field-strength vs. MGMT association (*n* = 256)

| Parameter | Methylated Rate | Odds Ratio | 95% CI |
| --- | ---: | ---: | --- |
| **Scanner (`TrioTim` vs. Other)** | 42.6% vs. 41.1% (*n* = 183 vs. 73) | **1.06** | [0.61, 1.85] |
| **Field Strength (`3.0T` vs. `1.5T`)** | 40.7% vs. 50.0% (*n* = 214 vs. 42) | **0.69** | [0.35, 1.33] |

Neither acquisition parameter shows a detectable association with MGMT status. Both intervals are wide, so a moderate association cannot be excluded—particularly for field strength, where only 42 subjects were scanned at 1.5T.

### Leakage optimism control (`SelectKBest k=30`, *n* = 256)

| Pipeline | Mean AUC | SD | NB 95% CI (*t*(24)) |
| --- | ---: | ---: | ---: |
| **Clean** (`SelectKBest` inside each training fold) | **0.453** | 0.066 | [0.380, 0.527] |
| **Leaky** (`SelectKBest` on full cohort before splitting) | **0.679** | 0.062 | [0.609, 0.748] |
| **Optimism Delta (`Leaky − Clean`)** | **+0.225** | — | **[+0.122, +0.328]** (*t* = +4.52, *p* = 0.0001) |

The delta is computed on unrounded fold means; subtracting the rounded display values gives `0.679 − 0.453 = 0.226`.

### 3. Transductive external validation (UPENN-GBM → TCGA-GBM)

Models were trained **once** on UPENN-GBM (*n* = 256, 42.2% methylated) and evaluated **once** on TCGA-GBM (*n* = 63, 42.9% methylated; prevalence shift **+0.7%**).

| Model | External AUC | 95% Bootstrap CI | DeLong *p* vs. 0.50 | PR-AUC | Brier (Raw / Recal.) |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Clinical-only** (Age + Sex, L2) | **0.492** | [0.350, 0.641] | 0.918 | 0.432 | 0.250 / 0.245 |
| **Aligned 284** (L2, *C* = 0.01) | **0.533** | [0.383, 0.680] | 0.664 | 0.477 | 0.262 / 0.244 |
| **Aligned 284** (LASSO, *C* = 0.1) | **0.548** | [0.403, 0.692] | 0.521 | 0.493 | 0.245 / 0.243 |
| **Aligned 284** (Random Forest) | **0.475** | [0.336, 0.627] | 0.745 | 0.492 | 0.248 / 0.245 |

### External power ceiling (Gate 2)

| Scope | Imaged Subjects | ~Labelled (62% yield) | Min Detectable AUC (95% CI > 0.50) |
| --- | ---: | ---: | ---: |
| **Open-access release (ours)** | 102 | 63 (27 pos, 36 neg) | **0.641** |
| **Full Bakas 2017 (`BRATS-TCGA-GBM`, incl. restricted)** | **135** | **83** (36 pos, 47 neg) | **0.623** |
| *Main `TCGA-GBM` DICOM collection (reference only)* | *262* | *162* (69 pos, 93 neg) | *0.590* |

The `BRATS-TCGA-GBM` TCIA release (`doi:10.7937/K9/TCIA.2017.KLXWJJ1Q`) distributes **102** open-access subjects with radiomic features (plus **33** restricted test cases = **135** total). Even with full restricted access, this collection can only exclude AUCs above **~0.62**.

---

## Methodological choices

| Choice | Rationale | Trade-off |
| --- | --- | --- |
| Hand-built semantic map (`data/feature_mapping.csv`) | Exact column names share zero overlap across releases | Assumes 2017 TCGA used matching bin count (16) and radius (1) |
| Nadeau–Bengio *t*(24) CIs | Accounts for fold overlap across 25 repeated CV splits | Wider than naive *t* or normal (*z*) intervals |
| Scanner-only ComBat (no `MGMT` covariate) | Prevents label leakage into batch parameters | Cannot transfer directly to unseen TCGA scanner batches |
| Two transductive steps on TCGA-GBM | Standardizes scale and selects KS-aligned features without labels | No longer zero-shot; requires full external cohort statistics up front |

---

## Limitations

* **Two transductive steps (no label leakage):** External validation uses TCGA-GBM's unlabeled feature distributions both to (1) **z-score** TCGA features and (2) **select** the 284 features passing KS *D* < 0.20. Both can only inflate performance, making the observed inconclusive external results conservative.
* **MGMT assay mismatch:** UPENN-GBM uses clinical molecular assays (pyrosequencing / MSP), whereas Ceccarelli et al. (2016) Table S1 derives TCGA-GBM MGMT calls from the **`MGMT-STP27`** model on DNA methylation array data.
* **Selection effect on imaged TCGA cases:** MGMT is missing in **39 / 102 (38%)** of the matched TCGA-GBM imaged subset versus **190 / 1,122 (17%)** in Ceccarelli S1A overall.
* **Pre-registration deviation:** Field strength (`3.0T` vs. `1.5T`) has a **12.0%** minority class, below the pre-registered **≥ 20%** threshold. Scanner model (`TrioTim` vs. other, **22.9%**) is the primary acquisition control.

---

## Data access & licensing

Raw cohort data are **not** committed to this repository (excluded via [`.gitignore`](.gitignore)). Download them directly from the original sources into `data/raw/`.

| Dataset | Source | License / Redistribution | Committed? |
| --- | --- | --- | --- |
| **UPENN-GBM** (12 structural `automaticsegm` CSVs, clinical, acquisition, `fe_params`) | TCIA (`UPENN-GBM`) | License not independently verified — see TCIA collection page | No |
| **TCGA-GBM Radiomics** (`TCGA_GBM_radiomicFeatures.csv`) | TCIA `BRATS-TCGA-GBM` (`doi:10.7937/K9/TCIA.2017.KLXWJJ1Q`) | CC BY 3.0 (open-access subset, *n* = 102) | No |
| **Ceccarelli et al. (2016) Table S1** (`NIHMS746836-supplement-8.xlsx`) | *Cell* 164:550–563 / PMC Author Manuscript | Publisher copyright (Elsevier) | No |

Code in this repository is licensed under the **MIT License** (see [`LICENSE`](LICENSE)).

---

## How to run

Tested with **Python 3.10+** in Google Colab.

```bash
git clone https://github.com/Mrunali-Mh03/gbm-radiomics-audit.git
cd gbm-radiomics-audit
pip install -r requirements.txt
# place the downloaded cohort files in data/raw/ (see data/raw/README.md)
jupyter notebook Glioma_Radiogenomics.ipynb
```

```text
├── data/
│   ├── raw/                        # Ignored by Git; place downloaded files here
│   │   └── README.md               # Which files to download, and from where
│   └── feature_mapping.csv         # Hand-built semantic map (38 base defs -> 462 pairs)
├── glcm_energy_raw_vs_zscore.png
├── Glioma_Radiogenomics.ipynb                  # Cells 1-7 (reproducible end-to-end audit)
├── requirements.txt
├── .gitignore
├── LICENSE
└── README.md
```

---

## Author

Mrunali Jitendra Mhatre · MSc Bioinformatics, School of Biotechnology and Bioinformatics, D. Y. Patil Deemed to be University, Navi Mumbai.

---

## References

1. **Bakas, S., et al. (2017).** Advancing The Cancer Genome Atlas glioma MRI collections with expert segmentation labels and radiomic features. *Scientific Data*, 4, 170117. `doi:10.1038/sdata.2017.117`
2. **Bakas, S., et al. (2017).** Segmentation labels and radiomic features for the pre-operative scans of the TCGA-GBM collection. *The Cancer Imaging Archive*. `doi:10.7937/K9/TCIA.2017.KLXWJJ1Q`
3. **Ceccarelli, M., et al. (2016).** Molecular profiling reveals biologically discrete subsets and pathways of progression in diffuse glioma. *Cell*, 164(3), 550–563.
4. **DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988).** Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. *Biometrics*, 44(3), 837–845.
5. **Hanley, J. A., & McNeil, B. J. (1982).** The meaning and use of the area under a receiver operating characteristic (ROC) curve. *Radiology*, 143(1), 29–36.
6. **Johnson, W. E., Li, C., & Rabinovic, A. (2007).** Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics*, 8(1), 118–127.
7. **Nadeau, C., & Bengio, Y. (2003).** Inference for the generalization error. *Machine Learning*, 52(3), 239–281.
