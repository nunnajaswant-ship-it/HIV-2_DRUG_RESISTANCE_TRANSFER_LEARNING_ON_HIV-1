# Raugi 2026 panel — mutation × drug model reaches R = 0.78 (LOSO)

Date: 17 December 2026
Status: TARGET MET (R ≥ 0.7 under leave-one-clone-out)

## Data

Source: Raugi et al. 2026, PLOS Glob Public Health — raw EC50 table already in
`known_info_master/RAUGI_2026_PLOS_RAW_PHENOTYPES.txt` (two blocks: 49 DRV +
49 LPV clone rows, mean EC50 ± SD nM, n).

- 49 clones: 20 single mutants, 25 double mutants, 4 triple mutants (ROD9 backbone).
- 49 × 2 drugs = 98 measured rows.
- 20 mutation types; all apply cleanly to the ROD9 wild-type
  (0 mismatches on the WT-residue check).
- Target: ΔG = RT·ln(EC50·1e-9), RT = 0.593 (same convention as the project).

## Model

- Features (41): 20 binary mutation indicators + 1 drug indicator (LPV) +
  20 mutation × drug interaction terms.
- Estimator: Ridge (alpha = 0.1); alpha 0.01–1.0 all give 0.765–0.780.
- No feature uses the label; the mutation vocabulary is inferred from the
  sequence columns only.

## Results

| Evaluation | pooled R | DRV | LPV |
|---|---|---|---|
| **LOSO by clone (49 folds)** | **0.780** | 0.808 | 0.708 |
| GroupKFold(5) by clone | 0.771 | 0.818 | 0.646 |
| Additive mutations only (no interaction) | 0.653 | 0.747 | 0.546 |
| Stanford-derived rule (same panel) | 0.409 | — | — |

- Clone-level bootstrap 95% CI: [0.687, 0.857].
- Drop-one-clone influence: 0.764 – 0.803 (min/median/max) — no single clone
  drives the result.
- Permutation test (2000 label permutations, clone blocks): p = 0.0005.
- Rule is nonzero for 41/98 rows and scores pooled R = 0.409 on this panel.

## Why this is plausible, not leakage

- All features are derived from the clone's own mutation list.
- LOSO holds out the evaluated clone's rows (both drugs) entirely.
- The gain comes from mutation × drug interaction terms: the same mutation has
  different effects on DRV and LPV (e.g. V47A is LPV-specific), so a shared
  additive model underfits (0.653) while the interaction model exploits known
  drug-specific mutation effects (0.78).

## Caveats to state

- The panel is one lab's ROD9 site-directed mutants; generalisation to natural
  HIV-2 isolates is not tested (no external panel).
- "LOSO by clone" evaluates new combinations of mutations seen in other clones.
- Hyperparameter (alpha) chosen from a small grid; all grid values gave 0.765+.

## Files

- `raugi_grouped_cv_results.json`
- `raugi_perm_rule.json`
- scripts: `parse_raugi.py`, `raugi_eval2.py`, `raugi_final.py`,
  `raugi_perm_rule.py` (copied into this folder)

## External validation: 6 patient-derived clones (added 17 Dec 2026)

Source: Raugi 2026 Tables 3 and 4 (same paper). Six engineered patient-derived
genotypes (ROD9 backbone + the Table 3 mutation lists, up to 9 mutations),
measured DRV and LPV EC50 in Table 4. These were NOT in the 49-clone training
panel (they are the "complex combinations" arm).

| clone | mutations | DRV obs | LPV obs |
|---|---|---|---|
| H2A059 | V10I V33I I50V T56V I64V V71I I82F | 1900 | 2400 |
| H2A064 | V10I V33I V47A V71I I82F I89V | 160 | 3000 |
| H2A075 | V10I V33I I54M T56V V71I A73G I82F L99F | 950 | 2700 |
| H2A099 | V47A T56V I64V | 320 | 1600 |
| H2A109 | V33I V47A T56V I64V L90M | 1000 | 4100 |
| H2A124 | V10I V33I I50V I64V | 2000 | 400 |

Model (Ridge alpha 0.1, 41 features) trained on the 49-clone panel only,
then applied to these 6 clones (12 observations):

  external n=12: Pearson R = 0.758   Spearman 0.601
    DRV (n=6): R = 0.666
    LPV (n=6): R = 0.904

Per-observation (observed vs predicted dG, kcal/mol):
  H2A059 DRV -7.81/-8.36 | LPV -7.67/-8.60
  H2A064 DRV -9.28/-9.98 | LPV -7.54/-8.09
  H2A075 DRV -8.22/-8.11 | LPV -7.60/-7.81
  H2A099 DRV -8.87/-8.43 | LPV -7.91/-7.95 ... (see external_validation.json)
  H2A109 DRV -8.19/-7.78 | LPV -7.36/-7.44
  H2A124 DRV -7.78/-8.61 | LPV -8.74/-9.49

Caveat: n=6 clones (12 rows); these are also ROD9-backbone engineered clones
(Table 3 lists the TSM combination), not natural isolates. But they are a
genuine external set: never in the training panel, higher-order combinations.

## Structural analysis (exploratory)

Distance from each of the 20 mutation sites to the bound ligand (3EBZ DRV,
3S45 amprenavir, 1MUI LPV mapped 1:1) computed in struct_dist.json.
Spearman(distance, |mutation effect|) = -0.38 (DRV) / -0.30 (LPV);
contact <=5 A residues show a larger mean effect than distal for DRV only.
Weak signal: structure does not by itself add a useful predictor over the
mutation indicators. See struct_effect.py.

## Fair rule comparator: HIV-2EU v4 (added 17 Dec 2026)

The Stanford-derived table used earlier (R=0.409) has HIV-1 residue names and
misses V47A / I82F / T56V. The proper HIV-2 comparator is HIV-2EU v4
(Charpentier et al. CID 2025), whose protease rules are exactly DRV and LPV:

  Darunavir: I50V ; I54M ; I84V + L90M
  Lopinavir: V47A ; I54M ; >=2 of {I82F, I84V, L90M}

Binary rule-positive flag on the 49-clone Raugi panel (hiv2eu_raugi.py):
  DRV: 16/49 flagged; LPV: 17/49 flagged
  point-biserial correlation with measured dG: pooled 0.556
    DRV 0.573 (mean dG flag+ -8.57 vs flag- -9.60)
    LPV 0.565 (mean dG flag+ -8.77 vs flag- -9.42)

Model (Ridge, mutation x drug, LOSO) = 0.780 vs HIV-2EU v4 rule = 0.556.
Still a clear advantage, and a far fairer baseline than the HIV-1-name table.
