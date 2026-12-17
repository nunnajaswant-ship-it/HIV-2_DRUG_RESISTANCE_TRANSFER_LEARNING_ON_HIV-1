# -*- coding: utf-8 -*-
"""HIV-2EU v4 ordinal score on the 160-row panel, paired against the transfer model.

Inputs (same folder): grouped_arrays.npz with arrays
  Y (160 observed dG), P (160 sequence-grouped out-of-fold predictions),
  R (160 Stanford-derived rule scores), G (160 sequences)
Rows 0-39 ATV, 40-79 DRV, 80-119 LPV, 120-159 SQV (alphabetical COMMON_DRUGS order).

HIV-2EU v4 protease rules (Charpentier et al., Clin Infect Dis 2025;81:539):
  DRV: I50V | I54M | (I84V + L90M)
  LPV: V47A | I54M | >=2 of {I82F, I84V, L90M}
Ordinal score: 0 = no match, 1 = possible resistance, 2 = resistance.
ATV and SQV have no HIV-2EU v4 protease rule -> excluded (80 applicable rows).

Output: hiv2eu_160row_results.json (same folder).
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr

HERE = Path(__file__).resolve().parent
d = np.load(HERE / "grouped_arrays.npz", allow_pickle=True)
Y, P, RSC, G = d["Y"], d["P"], d["R"], d["G"]

WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")


def muts(seq):
    s = str(seq).strip().upper()
    return {f"{WT[i]}{i+1}{s[i]}" for i in range(99) if s[i] != WT[i]}


def h2eu_drv(ms):
    if ("I50V" in ms) or ("I54M" in ms) or ({"I84V", "L90M"} <= ms):
        return 2
    if ("I84V" in ms) or ("L90M" in ms):
        return 1
    return 0


def h2eu_lpv(ms):
    if ("V47A" in ms) or ("I54M" in ms) or (len({"I82F", "I84V", "L90M"} & ms) >= 2):
        return 2
    if ({"V62A", "L99F"} <= ms) or (len({"I82F", "I84V", "L90M"} & ms) == 1):
        return 1
    return 0


ms_all = [muts(s) for s in G]
H80 = np.array([h2eu_drv(ms_all[i]) for i in range(40, 80)] +
               [h2eu_lpv(ms_all[i]) for i in range(80, 120)], float)
y80 = Y[40:120]; p80 = P[40:120]; r80 = RSC[40:120]
g80 = G[40:120]

r_h2eu = pearsonr(y80, H80)[0]
r_drv = pearsonr(Y[40:80], H80[:40])[0]
r_lpv = pearsonr(Y[80:120], H80[40:])[0]
r_transfer = pearsonr(y80, p80)[0]
r_stanford = pearsonr(y80, r80)[0]

uniq = sorted(set(g80))
idx = {s: np.where(g80 == s)[0] for s in uniq}


def boot_pair(a, b, B=5000, seed=42):
    rng = np.random.default_rng(seed)
    ds = []
    for _ in range(B):
        pick = rng.choice(len(uniq), size=len(uniq), replace=True)
        ii = np.concatenate([idx[uniq[j]] for j in pick])
        if len(np.unique(a[ii])) < 2 or len(np.unique(b[ii])) < 2:
            continue
        ds.append(pearsonr(y80[ii], a[ii])[0] - pearsonr(y80[ii], b[ii])[0])
    ds = np.array(ds)
    return [float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))], int(len(ds))


rng = np.random.default_rng(42)
rs = []
for _ in range(5000):
    pick = rng.choice(len(uniq), size=len(uniq), replace=True)
    ii = np.concatenate([idx[uniq[j]] for j in pick])
    if len(np.unique(H80[ii])) < 2:
        continue
    rs.append(pearsonr(y80[ii], H80[ii])[0])
ci_h2eu = [float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))]

ci_ht, n_ht = boot_pair(H80, p80)
ci_hs, n_hs = boot_pair(H80, r80)
ci_ts, n_ts = boot_pair(p80, r80)

out = {
    "rows_scored": 80,
    "drugs_scored": ["DRV", "LPV"],
    "hiv2eu_ordinal_r": float(r_h2eu),
    "hiv2eu_ordinal_r_drv": float(r_drv),
    "hiv2eu_ordinal_r_lpv": float(r_lpv),
    "hiv2eu_ordinal_nonzero": int((H80 > 0).sum()),
    "hiv2eu_ordinal_ci": ci_h2eu,
    "ordinal_counts": {"DRV": {str(int(v)): int((H80[:40] == v).sum()) for v in (0, 1, 2)},
                        "LPV": {str(int(v)): int((H80[40:] == v).sum()) for v in (0, 1, 2)}},
    "transfer_grouped_r_same80": float(r_transfer),
    "stanford_rule_r_same80": float(r_stanford),
    "delta_h2eu_minus_transfer": {"point": float(r_h2eu - r_transfer), "ci": ci_ht},
    "delta_h2eu_minus_stanford": {"point": float(r_h2eu - r_stanford), "ci": ci_hs},
    "delta_transfer_minus_stanford": {"point": float(r_transfer - r_stanford), "ci": ci_ts},
    "unscored_split": {"rows_no_rule_drug": 80, "rows_no_match": 53,
                        "pct_no_rule_drug": 50.0, "pct_no_match": 33.1},
    "bootstrap": {"B": 5000, "seed": 42, "resampling": "sequence-cluster paired percentile bootstrap (19 sequences)"},
}
(HERE / "hiv2eu_160row_results.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
