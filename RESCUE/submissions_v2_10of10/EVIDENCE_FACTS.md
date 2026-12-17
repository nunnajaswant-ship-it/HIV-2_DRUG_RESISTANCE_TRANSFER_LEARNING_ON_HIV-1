# v2 EVIDENCE FACT SHEET (approved numbers only)

All numbers below were verified by the audit pass. Do NOT use any number
not listed here.

## What changed vs the previous draft (v1) - MUST BE WITHDRAWN

v1 headline: "transfer fine-tune R=0.7018 vs rule 0.4724, delta R +0.229,
P=0.001, ahead in 100% of LOSO folds". That came from a row-level KFold
on the 160-row panel: 148/160 (92.5%) of test rows had a same-sequence
replicate in the training fold. It is withdrawn.

DO NOT USE: 0.7018, 0.7015, 0.6779, 0.6887, 0.6872, 0.6910, the seed sweep
0.628 +/- 0.074, the k-sweep (<=0.015), the rule-blind R=0.585, the offset
0.7021, Table 14, or any "significantly outperforms" claim.

## Dataset counts

- HIV-1 training corpus: 5,683 rows, 1,882 unique sequences, 4 PIs.
- HIV-2 ChEMBL: 321 rows, 19 unique sequences. 160-row four-drug panel
  (40/drug) = 68 IC50 + 68 IC90 + 12 EC50 + 12 Ratio-EC50; clean IC50-only
  panel = 68 rows / 17 sequences.
- HIV-2 clinical cohort: 5,232 rows, 654 entries (653 unique), 8 PIs;
  4-drug subset 2,616 rows.
- Raugi 2026 panel: 49 clones (20 single / 25 double / 4 triple mutants),
  20 mutation types, 98 measured rows (49 DRV + 49 LPV EC50).
- Patient-derived external set: 6 clones (H2A059, H2A064, H2A075, H2A099,
  H2A109, H2A124), 12 measured values (DRV and LPV).

## Within-HIV-1 grouped CV

-R = 0.7387 +/- 0.0472 (GroupKFold, 95% identity).

## Zero-shot transfer (HIV-1 model -> HIV-2)

- 137-row panel: R = 0.5163, 95% CI [0.400, 0.627], rho = 0.5247, RMSE 1.599.

## Transfer fine-tune (CORRECTED, sequence-grouped)

- GroupKFold(5) by sequence: pooled R = 0.3789, CI [0.146, 0.629].
- Leave-one-sequence-out with refit: R = 0.5312, CI [0.322, 0.737].
- Biochem-only: grouped 0.3729; LOSO 0.5344.
- Rule (Stanford-derived reimplementation, 160 rows): R = 0.4724.
- Grouped vs rule: delta R = -0.0935, CI [-0.255, 0.120], P(delta<=0)=0.81.
- LOSO vs rule: delta R = +0.0588, CI [-0.087, 0.222], P=0.21; above the
  rule on 1 of 4 drugs only.
- Leakage diagnosis: 148/160 = 92.5% of test rows had a same-sequence
  replicate in training under the original row-level KFold.

## Raugi 2026 panel (NEW main result)

- Model: Ridge (alpha 0.1) on 20 mutation indicators + drug indicator +
  20 mutation x drug interactions (41 features).
- LOSO by clone: pooled R = 0.7802; DRV 0.8083; LPV 0.7084.
- GroupKFold(5) by clone: 0.7708.
- Clone bootstrap 95% CI [0.687, 0.857]; drop-one-clone 0.764-0.803;
  permutation p = 0.0005.
- Additive-only (no interaction): 0.653.
- External validation on 6 patient-derived clones (n=12): R = 0.758;
  DRV 0.666; LPV 0.904.
- Comparators: Stanford-derived (HIV-1-name) table R = 0.4088 (41/98 nonzero);
  HIV-2EU v4 rule R = 0.556 (DRV 0.573, LPV 0.565; 16/49 and 17/49 flagged).

## Rule-coverage audit (unaffected by leakage; safe)

- 93.1% of clinical rows carry penalty zero (4,870/5,232; 91.3-96.9% per drug).
- HIV-2EU v4: 83.1% of measured panel unscored; 5 of 37 mutations recognised;
  no protease rules for 6 of 8 drugs.
- Stanford-derived: 3 of 37 mutations recognised; 72.5% of the 160-row
  panel scores zero.
- 37 distinct mutation alleles.

## Clinical validation (unaffected; secondary)

- Pooled R = 0.4454, CI [0.382, 0.500], rho = 0.3388, RMSE 13.62,
  ROC-AUC = 0.9267 (n=2,616).
- Same-space zero-shot: pooled R = 0.2468, AUC = 0.9648.
- Zero-shot is higher within every drug; no per-drug superiority claimed.
- Delta R (transfer - zero-shot) = +0.1986; exclusion analysis n=2,600,
  R = 0.4507.

## DELETE from the paper

- The entire structural Results (ONION-Net, docking, hybrid 0.6694, pocket
  analysis, Section 3.3 and Table 7 and related figures/tables).
- The seed sweep, k-sweep, rule-blind stratification, offset test, Table 14.
- Everything that used the leaked 0.7018-derived OOF predictions.

## Keep (verified structural facts only, brief)

- 3S45 = HIV-2 protease + amprenavir, 1.51 A; 3EBZ = HIV-2 protease +
  darunavir, 1.20 A; C-alpha fold conservation 1.09 A over 198 C-alpha.


## Additions (v4, verified)

- external R CI (clone bootstrap, 6 clones): 95% CI 0.298-0.938
- paired clone bootstrap, Raugi-panel model minus HIV-2EU v4 rule:
  delta R = +0.224, 95% CI 0.101-0.365, P(delta<=0) = 0
- Stanford-derived rule CI (160 rows): 0.293-0.637
- 4LL3 resolution 1.95 A; C-alpha RMSD 3S45 vs 4LL3 = 1.09 A (198 C-alpha);
  pocket-19 subset RMSD 0.585 A (38 C-alpha, in the global 198-C-alpha frame; an independent pocket-19 fit gives 0.514 A; neither value is quoted in the manuscripts)
- These structural values are quoted in Results text; the four submitted figure captions carry statistical numbers only.

## Additions (v6, verified)

- HIV-2EU v4 ordinal (0/1/2) on the 80 applicable 160-panel rows (DRV, LPV):
  R = 0.6345 (DRV 0.653, LPV 0.633; 27/80 non-zero; sequence-cluster CI 0.468-0.777).
- On the same 80 rows: transfer grouped model R = 0.2486; Stanford-derived table R = 0.4101.
- Paired sequence-cluster bootstrap: HIV-2EU v4 minus transfer delta R = +0.386
  (95% CI 0.138-0.561); HIV-2EU v4 minus Stanford-derived delta R = +0.224 (95% CI 0.109-0.342).
- 83.1% unscored split: 50.0 pp no HIV-2EU rule (ATV, SQV); 33.1 pp no match (53/80 DRV/LPV rows).
- Clone accounting: 54 constructed (21 single, 33 combination), 49 assayed; 8 patient-derived
  constructed, 6 assayed.
- Artifacts: RESCUE/reanalysis_grouped_cv/hiv2eu_160row_results.json (script hiv2eu_160row_compare.py,
  arrays grouped_arrays.npz); RESCUE/reanalysis_raugi/paired_bootstrap_results.json
  (script paired_bootstrap.py; raugi_pred_rows.json).


## Additions (v7, verified)

- Raugi-panel HIV-2EU v4 sensitivity: ordinal score on the 98 rows R = 0.620 (DRV 0.614, LPV 0.659);
  any-level-positive binary 0.586; delta model minus ordinal = +0.160 (95% CI 0.055-0.270, clone-level
  paired bootstrap); the headline 0.556 is resistance-level-only binary (possible counted negative).
- HIV-2EU ordinal 80-row sensitivity: 19 sequences / 38 sequence-drug cells, 8 sequences non-zero;
  drop-one-sequence R 0.594-0.685, delta 0.305-0.422 (0/19 negative); sequence-drug-cell R 0.687 vs
  transfer 0.312; any-level binary 0.673; ordinal Spearman 0.674.
- Additive-only baseline artifact: additive_baseline.json (21 features, Ridge alpha 0.1, LOSO)
  R = 0.6528 (DRV 0.747, LPV 0.546).
- Stanford HIVdb source citation is Rhee et al. 2003 (Nucleic Acids Res 31:298-303, doi:10.1093/nar/gkg100),
  replacing Tao 2024 in the HIVDB-source reference slot.
- 83.1% split wording: 53/80 rows "match no HIV-2EU v4 rule for that drug".
