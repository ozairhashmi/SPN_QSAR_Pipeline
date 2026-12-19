# SPN_QSAR_Pipeline

A quantitative structure–activity relationship (QSAR) pipeline for predicting antibacterial activity against *Streptococcus pneumoniae*, from raw ChEMBL records through to a ranked in-house screening library.

This is the first of two repositories supporting the study. The mechanism-of-action work that follows on from the confirmed actives lives in [SPN_MOA](https://github.com/ozairhashmi/SPN_MOA).

---

## What this pipeline does

It curates public pneumococcal MIC data, trains and validates classifiers across a grid of activity thresholds together with a regression on the continuous potency scale, establishes what the trained models actually rely on, and applies them to an in-house synthetic library with an explicit applicability-domain treatment.

Two design choices are worth stating up front, because they shape every result:

1. **Every model is benchmarked against a read-across baseline** evaluated on identical splits. A one-nearest-neighbour Tanimoto predictor is a strong baseline on bioactivity data, and a classifier reported without one cannot be interpreted.
2. **The applicability domain is measured, not assumed.** The screened library is chemically distant from the public training data, and the pipeline reports how distant rather than silently extrapolating.

---

## Pipeline stages

Scripts are numbered in execution order. `common.py` holds shared helpers.

| Script | Stage |
|---|---|
| `01_curate.py` | Retrieve and filter ChEMBL MIC records; standardise structures; harmonise potency to pMIC; estimate the assay noise floor from replicate measurements |
| `02_featurise.py` | Morgan fingerprints (radius 2), molecular descriptors, MACCS keys, and read-across (RASAR) descriptors derived from each compound's nearest training neighbours |
| `03_diagnostics.py` | Dataset modelability index, activity-cliff detection via the structure–activity landscape index, prevalence by threshold |
| `04_split.py` | Cluster splitting on fingerprint similarity, so near-analogues cannot span the train/test boundary |
| `05_select_features.py`<br>`05b_consensus_features.py`<br>`05c_nested_check.py` | Feature selection by several criteria, consensus across them, and a nested check that selection is not leaking |
| `06_train_classification.py`<br>`06b_bootstrap_holdout.py` | Train classifiers at each activity threshold; bootstrap the hold-out for interval estimates |
| `07_train_regression.py` | Regression on the continuous pMIC scale |
| `08_conformal.py` | Conformal / selective-prediction analysis |
| `09_validate.py` | Y-randomisation, enrichment factors, BEDROC, and the read-across baseline comparison |
| `10_screen.py` | Score the in-house library at each threshold with applicability-domain flags |
| `11_shap.py` | SHapley Additive exPlanations, aggregated by descriptor block |
| `12_learning_curves.py` | Learning curves and applicability-domain coverage as functions of training-set size |
| `13_union_shortlist.py` | Combine calls across the 1 µM and 10 µM screens into the assay shortlist |

---

## Output layout

Results are written per activity threshold and feature-selection variant, for example `1uM_majority/`, `10uM_borda_block/`:

```
qsar_v3/
├── curated_mic.csv              # curated dataset
├── curation_attrition.csv       # what was dropped and why, at each filter
├── assay_reproducibility.csv    # measurement noise floor
├── splits.csv                   # cluster assignment
├── shap_runs_summary.csv        # read-across share of attribution, per run
├── <threshold>_<selection>/
│   ├── performance.csv          # every model, with read-across baselines
│   ├── learning_curve.csv
│   ├── domain_coverage.csv
│   ├── y_scrambling.csv
│   ├── enrichment.csv
│   ├── shap_importance.csv
│   └── regression/
│       ├── performance.csv
│       └── predictions_test.csv
└── screening/
    ├── screening_<threshold>.csv   # per-compound scores and domain flags
    ├── union_set.csv
    └── union_assayed.csv           # the fifteen compounds taken to assay
```

`curation_attrition.csv` is worth reading first: it records how 32,220 raw activity records became 10,202 modelled compounds, filter by filter.

---

## Requirements

Python 3.9 or later, with:

```
rdkit
numpy
pandas
scikit-learn
xgboost
shap
scipy
matplotlib
```

Model artefacts record the scikit-learn version used at fit time. Predictions made with a different version are flagged rather than silently accepted, because tree-ensemble behaviour is not guaranteed stable across releases.

---

## Running it

```bash
python 01_curate.py          # then 02, 03, ... in numerical order
```

Each script reads the previous stage's outputs from the results directory and writes its own. Stages are resumable: re-running a script overwrites only its own outputs.

The curation step requires network access to ChEMBL. Everything downstream runs offline from the curated file.

---

## Key reported results

From the run described in the accompanying paper:

- **10,202** compounds curated from 32,220 ChEMBL activity records
- Assay noise floor **0.755** log units between source documents, **0.838** across all replicates
- Regression hold-out **RMSE 0.8751** log units, 73.7 % of compounds within one log unit — between 1.04 and 1.16 times the measurement error
- Y-randomisation over 100 permutations, **p = 0.0099**
- Early enrichment **2.95** at the top 1 %, which is 86 % of the attainable ceiling
- Selective prediction **99.3 %** accuracy over the most confident 20 % of the hold-out
- Read-across share of SHAP attribution **28.8 % to 61.7 %**, ranking first in every model–threshold combination
- Library of **4,164** compounds, median maximum Tanimoto to training **0.31**; **5** compounds inside the applicability domain
- Prospective assay: **4 of 5** predicted actives and **1 of 10** predicted inactives inhibited; MCC **0.700**, Fisher exact **p = 0.0170**

---

## Limitations

- The screened library lies almost entirely outside the models' applicability domain. The enrichment reported above was obtained under extrapolation, on fifteen compounds. The association is established; its magnitude is not well estimated.
- On this dataset the trained classifiers perform at the level of the read-across baseline rather than above it. Whether that holds for other organisms or descriptor sets is untested here.
- Individual descriptor rankings below the read-across block are unstable across selection criteria, so no short list of activity-determining substructures should be drawn from them.

---

## Citation

If you use this pipeline, please cite the accompanying paper. Repository issues and pull requests are welcome.
