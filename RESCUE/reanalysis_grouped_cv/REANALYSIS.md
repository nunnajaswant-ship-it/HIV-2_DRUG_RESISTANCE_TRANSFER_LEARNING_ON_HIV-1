# Sequence-grouped reanalysis of the HIV-2 transfer benchmark

Date: 17 December 2026
Environment: `D:\_hiv2_venv` (numpy 1.26.4, pandas 2.2.1, scipy 1.12.0,
scikit-learn 1.4.1.post1, xgboost 2.0.3, biopython 1.83, torch 2.2.1+cpu)

## What was wrong

`transfer_learning_v2.transfer_finetune_oof` calls `kfold_oof`, which uses
plain row-level `KFold(n_splits=5, shuffle=True, random_state=42)`.
With 160 rows over 19 unique sequences (40 rows per drug, ~2.1 rows per
sequence per drug), **148/160 (92.5%) of test rows have a same-sequence
replicate in their training fold**.

The manuscript states "all cross-species results use GroupKFold" (§3.1) while
Table 6 / §2.4 say "KFold-OOF pooling" - the two statements disagreed and the
code matched the second.

## Reproduction (leaked split, unchanged code)

    transfer_finetune_oof(biochem, T4_RF, seed 42)
      MEAN R = 0.701762  (manifest 0.701843; diff 0.00008)
      ATV/r 0.6123  DRV/r 0.8273  LPV/r 0.5440  SQV/r 0.7046

So the environment reproduces the published number.

## Reanalysis: same data, same model, same seed, split by sequence

`reproduce_grouped_cv.py`

| Protocol | MEAN R | n |
|---|---|---|
| Leaked KFold (as published) | 0.7018 | 160 |
| **GroupKFold(5) by sequence** | **0.3789** | 160 |
| **Leave-one-sequence-out, refit (19 folds)** | **0.5312** | 160 |
| GroupKFold, biochem only (no meta) | 0.3729 | 160 |
| LOSO refit, biochem only (no meta) | 0.5344 | 160 |

Per-drug, GroupKFold by sequence:
ATV/r 0.1627 · DRV/r 0.2011 · LPV/r 0.2748 · SQV/r 0.5258
Per-drug, LOSO refit:
ATV/r 0.3049 · DRV/r 0.4074 · LPV/r 0.3764 · SQV/r 0.6668

Sequence-clustered 95% CI (2,000 resamples) for the grouped pooled R:
[0.146, 0.629] (from step 3).

The HIV-1 meta-feature adds ~+0.006 grouped (0.3789 vs 0.3729) and -0.003
LOSO (0.5312 vs 0.5344) - still no measurable transfer gain.

## Head-to-head against the rule (same 160 rows, rule R = 0.4724)

`reproduce_headtohead.py` (+ sequence-clustered paired bootstrap 5,000 resamples)

| Model evaluation | model R | rule R | ΔR | 95% CI ΔR | P(ΔR ≤ 0) |
|---|---|---|---|---|---|
| Leaked KFold (as published) | 0.7018 | 0.4724 | +0.229 | [0.060, 0.408] | 0.001 |
| GroupKFold by sequence | 0.3789 | 0.4724 | **−0.0935** | [−0.255, 0.120] | 0.809 |
| LOSO with refit | 0.5312 | 0.4724 | **+0.0588** | [−0.087, 0.222] | 0.212 |

Per-drug, GroupKFold (model vs rule):
ATV/r 0.163 vs 0.391 · DRV/r 0.201 vs 0.541 · LPV/r 0.275 vs 0.393 · SQV/r 0.526 vs 0.562
Per-drug, LOSO refit:
ATV/r 0.305 vs 0.391 · DRV/r 0.407 vs 0.541 · LPV/r 0.376 vs 0.393 · SQV/r 0.667 vs 0.562

## Conclusion

The reported "significantly outperforms the rule" result (R=0.7018 versus
0.4724, ΔR=+0.229, P=0.001) does **not** survive sequence-grouped evaluation.
Under GroupKFold by sequence the model is **below** the rule (0.379 vs 0.472,
ΔR −0.094, 95% CI −0.255 to +0.120). Under leave-one-sequence-out refit it is
slightly above (0.531 vs 0.472, ΔR +0.059, CI −0.087 to +0.222) but the
difference is not significant, and it is above the rule on only 1 of 4 drugs
(SQV/r).

The apparent advantage was inflated by same-sequence replicate leakage; the
honest conclusion is that the transfer model and the Stanford-derived rule are
not distinguishable on this panel, and the pre-registered claim of
superiority cannot be sustained.

## What is unaffected

- Zero-shot evaluation (0.5163 on 137 rows) — no HIV-2 training, no leakage.
- Clinical validation — model trained on 160 rows, not OOF.
- Rule-coverage audit (93.1% zeros; 83.1% HIV-2EU-unscored; 5/37 mutations).
- Everything else in the manifests not derived from the 5-fold HIV-2 OOF split.

## Files

- `grouped_results.json` — grouped + LOSO, with/without meta
- `grouped_headtohead.json`, `grouped_headtohead_clean.json` — grouped vs rule
- `loso_headtohead.json` — LOSO refit vs rule
- `reproduce_grouped_cv.py`, `reproduce_headtohead.py` — scripts
