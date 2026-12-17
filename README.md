# Cross-species transfer learning from HIV-1 to HIV-2 for protease-inhibitor resistance prediction: feasibility, limits, and a coverage audit of rule-based interpretation

> **CORRECTION (17 Dec 2026).** The earlier 0.7018 vs 0.4724 benchmark was produced by a
> row-level KFold in which 148/160 test rows had a same-sequence replicate in training.
> Under sequence-grouped CV the transfer fine-tune reaches 0.3789 (GroupKFold) / 0.5312
> (leave-one-sequence-out refit) versus 0.4724 for the rule: no superiority. The corrected
> evidence is in `RESCUE/reanalysis_grouped_cv/` and `RESCUE/reanalysis_raugi/`.


Code, curated data, and verified result manifests for the manuscript:

> **Cross-species transfer learning from HIV-1 to HIV-2 for protease-inhibitor resistance
> prediction: feasibility, limits, and a coverage audit of rule-based interpretation**
> Nunna Jaswanth Sriram — Department of Artificial Intelligence & Engineering,
> Amrita Vishwa Vidyapeetham, Bengaluru, India.

---

## Manuscript

- **PDF (read this first):** [`submission/HIV2_cross_species_transfer_manuscript.pdf`](submission/HIV2_cross_species_transfer_manuscript.pdf)
- **Source (HTML):** [`RESCUE/manuscript_corrected.html`](RESCUE/manuscript_corrected.html) — open in a browser and print to PDF to regenerate

## Project flowchart

[`RESCUE/PROJECT_FLOWCHART.html`](RESCUE/PROJECT_FLOWCHART.html) — a complete, pin-to-pin record of the
whole project in eight phases, from problem definition through data acquisition, curation, feature
engineering, modelling, the transfer protocol, evaluation, the data-integrity findings, the public
release, and the review-driven revisions. It states plainly which claims are upheld, which are
qualified, and which failed. A printable version is at
[`submission/PROJECT_FLOWCHART.pdf`](submission/PROJECT_FLOWCHART.pdf).

## Overview

HIV-2 is intrinsically resistant to several protease inhibitors, yet resistance-interpretation
tools (including the Stanford HIVDB and the rule-based HIV-2EU) are calibrated on HIV-1, and no
machine-learning predictor of HIV-2 protease-inhibitor resistance has been published.

This repository contains the first machine-learning framework for HIV-2 protease-inhibitor
resistance prediction. The model is pre-trained on 5,683 curated HIV-1 phenotypic assays, applied
zero-shot to HIV-2, and then fine-tuned on a 160-row HIV-2 ChEMBL panel. It is evaluated against
**measured** HIV-2 binding affinities and against 2,616 never-seen HIV-2 clinical
genotype–phenotype rows. No clinical label ever enters training.

## Headline results (corrected 17 Dec 2026)

| Result | Value |
|---|---|
| Within-HIV-1 grouped CV (95% identity) | R = 0.7387 +/- 0.0472 |
| Zero-shot HIV-1 -> HIV-2 transfer (137 rows) | R = 0.5163 (95% CI 0.400-0.627) |
| Transfer fine-tune, sequence-grouped CV (5-fold) | R = 0.3789 (95% CI 0.146-0.629) |
| Transfer fine-tune, leave-one-sequence-out refit | R = 0.5312 (95% CI 0.322-0.737) |
| Rule comparator (Stanford-derived, 160 rows) | R = 0.4724 |
| Transfer vs rule, grouped | dR = -0.094 (95% CI -0.255 to 0.120), P(dR<=0) = 0.81 |
| Transfer vs rule, LOSO refit | dR = +0.059 (95% CI -0.087 to 0.222), P = 0.21 |
| Raugi 2026 49-clone panel, mutation x drug Ridge, LOSO | **R = 0.780** (95% CI 0.687-0.857) |
| Same model, external 6 patient-derived clones | **R = 0.758** (n=12) |
| HIV-2EU v4 rule comparator, Raugi panel | R = 0.556 |
| Clinical benchmark label that is zero (no rule matched) | 93.1% of 5,232 rows |
| Mutations in measured panel covered by Stanford-derived rules | 3 of 37 |
| Mutations covered by the official HIV-2EU v4 rules | 5 of 37 |
| Measured panel unscored by official HIV-2EU v4 | 83.1% |
| Clinical drugs with no HIV-2EU protease rules | 6 of 8 |
| External clinical validation (2,616 never-seen rows) | pooled R = 0.4454, ROC-AUC = 0.927 |

The earlier 0.7018 benchmark was withdrawn (sequence leakage: 148/160 test rows
had a same-sequence replicate in training under the original row-level KFold).
Under sequence-grouped CV the transfer fine-tune does not beat the rule
(0.3789 vs 0.4724); the leave-one-sequence-out refit is likewise not
significant (0.5312 vs 0.4724). The positive result is on the Raugi 2026 panel:
a Ridge model on mutation-by-drug interactions reaches LOSO R = 0.780
(CI 0.687-0.857) and external R = 0.758 on six patient-derived clones, versus
0.556 for the official HIV-2EU v4 rule.

## Repository structure

```
.
├── README.md
├── LICENSE
├── CITATION.cff
├── requirements.txt
├── data/                       Curated input datasets (see data/README.md)
├── opencode_shared/            Feature-extraction and shared utilities
└── RESCUE/
    ├── BENCHMARK/              Benchmark, transfer-learning and validation pipeline
    │   ├── benchmark_config.py            Central configuration (paths, drugs, splits)
    │   ├── transfer_learning*.py          Zero-shot / transfer fine-tuning models
    │   ├── clinical_validation_final.py   Locked external clinical validation
    │   ├── capture_per_row_predictions.py Per-row predictions (integrity-gated)
    │   ├── head_to_head_paired.py         Model vs rule on measured phenotypes
    │   ├── loso_head_to_head.py           Leave-one-sequence-out robustness
    │   ├── analysis_rule_coverage.py      Rule coverage / blindness (Stanford-derived)
    │   ├── analysis_hiv2eu_coverage.py    Coverage of the official HIV-2EU v4 rules
    │   └── results/                       Result manifests (JSON) + per-row predictions
    ├── journal_render/
    │   ├── render_*.py                    Biological + result figure renderers
    │   └── figures/                       Manuscript figures (PNG, 600 dpi)
    ├── manuscript_corrected.html          Full manuscript (open in a browser; print to PDF)
    ├── metrics_manifest.json              Reproducible evaluation manifest
    └── legacy_rerun_results.json          Honest re-run of previously reported numbers
```

## Installation

Python 3.12 is required. The exact environment used for every reported number:

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# Linux / macOS
source .venv/bin/activate

pip install -r requirements.txt
```

`requirements.txt` pins the versions that reproduce the results exactly
(`numpy==1.26.4`, `pandas==2.2.1`, `scipy==1.12.0`, `scikit-learn==1.4.1.post1`,
`xgboost==2.0.3`, `biopython==1.83`, `torch==2.2.1`).

> **Note.** `opencode_shared/utils.py` imports `torch` at module load (for RNG seeding).
> If `torch` is unavailable the feature-extraction import silently fails and the pipeline
> degrades to all-zero features. Install `torch` (CPU build is sufficient) before running.

## Reproducing the results

All paths resolve relative to the repository root, so the checkout can live anywhere.

```bash
# 1. Locked external clinical validation (v1; see RESCUE/reanalysis_grouped_cv for the corrected benchmark)
python RESCUE/BENCHMARK/clinical_validation_final.py

# 2. Per-row predictions, integrity-gated against the locked manifest
python RESCUE/BENCHMARK/capture_per_row_predictions.py

# 3. Head-to-head against rule-based interpretation on measured phenotypes (Table 8, Fig 7)
python RESCUE/BENCHMARK/head_to_head_paired.py

# 4. Leave-one-sequence-out robustness of that comparison (19 unique sequences)
python RESCUE/BENCHMARK/loso_head_to_head.py

# 5. Rule coverage / blindness analysis (Table 9, Fig 8)
python RESCUE/BENCHMARK/analysis_rule_coverage.py

# 6. Coverage of the official published HIV-2EU v4 rules (Table 9)
python RESCUE/BENCHMARK/analysis_hiv2eu_coverage.py

# 7. Regenerate every manuscript figure
python RESCUE/journal_render/render_biological_figures.py
python RESCUE/journal_render/render_result_figures.py
python RESCUE/journal_render/render_head_to_head_figure.py
python RESCUE/journal_render/render_study_design.py
python RESCUE/journal_render/render_rule_coverage_figure.py

# 8. Re-run all previously reported numbers on the curated corpus
python RESCUE/rerun_legacy_numbers.py
```

Each evaluation writes a JSON manifest to `RESCUE/BENCHMARK/results/`. The scripts embed
integrity gates: if a re-derived metric disagrees with the locked manifest beyond tolerance,
the run refuses to write output.

## Data

| File | Rows | Description | Source |
|---|---|---|---|
| `data/STANFORD_HIV1_GENUINE.csv` | 5,683 | Curated HIV-1 phenotypic assays (IC50 → ΔG) | Stanford HIVDB |
| `data/HIV2_PROTEASE_ML_READY_DATASET.csv` | 320 | HIV-2 protease-phenotype assays | ChEMBL (CHEMBL380 / CHEMBL5074) |
| `data/HIV2_CLINICAL_ML_READY_FLAT.csv` | 5,232 | HIV-2 clinical genotype–phenotype panel | Stanford HIVDB / mined literature |

All input files are hashed (SHA-256) inside every result manifest, so any modification of the
inputs is detectable. See `data/README.md` for full provenance.

## Figures

| Figure | Content |
|---|---|
| 1 | Study design |
| 2 | HIV-1 (HXB2) vs HIV-2 (ROD) protease sequence alignment |
| 3 | Chemical structures of the four protease inhibitors |
| 4 | HIV-2 pocket-19 architecture (3S45) |
| 5 | HIV-1 / HIV-2 homodimer Cα superimposition (RMSD 1.09 Å) |
| 6 | Modelled inhibitor poses in the HIV-2 pocket |
| 7 | Model vs rule-based interpretation on measured phenotypes |
| 8 | Coverage of rule-based interpretation (Stanford-derived and official HIV-2EU v4) |
| 9 | Cross-species transfer model performance |

Structural figures are rendered from experimental RCSB PDB entries only (3S45, 4LL3, 2AQU,
3OXC, 1MUI). No predicted or AI-generated structures are used.

## Citation

If you use this work, please cite the manuscript (see `CITATION.cff`).

## License

Released under the MIT License — see `LICENSE`.

## Contact

Nunna Jaswanth Sriram — `bl.sc.u4aie24029@bl.students.amrita.edu`


## Data licence

Code is MIT. Bundled data carry their sources' terms; see [DATA_LICENSE.md](DATA_LICENSE.md).
