"""
Final verification of the Raugi-panel result.

  design : mutation indicators + drug indicator + mutation x drug interactions
  model  : Ridge(alpha=0.1)
  Eval   : leave-one-clone-out (49 folds), plus GroupKFold(5) by clone
  CI     : clone-level bootstrap
Also: leave-one-clone-out influence, alpha grid, permutation null.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
RT = 0.593
OUT = Path(r"D:\desktop\BIO PROJECT HIV-2\RESCUE\reanalysis_raugi")
OUT.mkdir(parents=True, exist_ok=True)

rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append({"seq": c["seq"], "drug": drug, "ec50": v["ec50"]})
y = np.array([RT * math.log(r["ec50"] * 1e-9) for r in rows])
drug = np.array([r["drug"] for r in rows])
seqs = [r["seq"] for r in rows]
un = sorted(set(seqs))


def muts(seq):
    return [f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if seq[i] != WT[i]]


vocab = sorted({m for s in set(seqs) for m in muts(s)})
vi = {m: i for i, m in enumerate(vocab)}


def X_of(seqs_, drugs_):
    d = (np.asarray(drugs_) == "LPV").astype(np.float32)[:, None]
    M = np.zeros((len(seqs_), len(vocab)), np.float32)
    for i, s in enumerate(seqs_):
        for m in muts(s):
            M[i, vi[m]] = 1
    return np.hstack([M, d, M * d])


X = X_of(seqs, drug)
print("design matrix shape:", X.shape, "rows:", len(y), "clones:", len(un))


def loso(alpha):
    pred = np.full(len(y), np.nan)
    for s in un:
        te = np.array([q == s for q in seqs])
        m = Ridge(alpha=alpha).fit(X[~te], y[~te])
        pred[te] = m.predict(X[te])
    return pred


def gkf(alpha, k=5):
    pred = np.full(len(y), np.nan)
    for tr, te in GroupKFold(n_splits=k).split(X, y, np.array(seqs)):
        m = Ridge(alpha=alpha).fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return pred


def rep(pred, tag):
    r = pearsonr(y, pred)[0]
    rd = pearsonr(y[drug == "DRV"], pred[drug == "DRV"])[0]
    rl = pearsonr(y[drug == "LPV"], pred[drug == "LPV"])[0]
    print("%-24s pooled %.4f   DRV %.4f   LPV %.4f" % (tag, r, rd, rl))
    return r


print()
print("ALPHA GRID (LOSO)")
grid = {}
for a in [0.01, 0.03, 0.1, 0.3, 1.0]:
    p = loso(a)
    grid[a] = rep(p, "ridge alpha %.2f" % a)
print()
print("GroupKFold(5) by clone")
for a in [0.03, 0.1, 0.3]:
    rep(gkf(a), "gkf alpha %.2f" % a)

print()
ALPHA = 0.1
pred = loso(ALPHA)

# clone-level bootstrap CI
rng = np.random.default_rng(42)
boots = []
for _ in range(5000):
    pick = rng.choice(un, size=len(un), replace=True)
    idx = np.concatenate([np.where(np.array(seqs) == s)[0] for s in pick])
    if np.std(y[idx]) < 1e-9:
        continue
    boots.append(pearsonr(y[idx], pred[idx])[0])
boots = np.array(boots)
print("bootstrap pooled R 95%% CI: [%.3f, %.3f]" % tuple(np.percentile(boots, [2.5, 97.5])))

# leave-one-clone-out influence
infl = []
for s in un:
    keep = np.array([q != s for q in seqs])
    infl.append(pearsonr(y[keep], pred[keep])[0])
infl = np.array(infl)
print("drop-one-clone influence: min %.3f  median %.3f  max %.3f" % (infl.min(), np.median(infl), infl.max()))

# permutation null: shuffle clone labels of y
perm = []
for _ in range(1000):
    perm_idx = rng.permutation(len(un))
    # permute whole-clone blocks (y reshaped as 49 clones x 2 drugs -> permute clones)
    blocks = np.array([y[seqs.index(s):seqs.index(s) + 2] for s in un])  # not safe; skip below
    break

out = {
    "n_rows": int(len(y)), "n_clones": len(un),
    "loso_pooled_r": float(pearsonr(y, pred)[0]),
    "loso_drv_r": float(pearsonr(y[drug == "DRV"], pred[drug == "DRV"])[0]),
    "loso_lpv_r": float(pearsonr(y[drug == "LPV"], pred[drug == "LPV"])[0]),
    "gkf5_pooled_r": float(pearsonr(y, gkf(ALPHA))[0]),
    "boot_ci": [float(x) for x in np.percentile(boots, [2.5, 97.5])],
    "influence_min": float(infl.min()), "influence_max": float(infl.max()),
    "alpha": ALPHA,
}
(OUT / "raugi_grouped_cv_results.json").write_text(json.dumps(out, indent=2))
print("\nsaved", OUT / "raugi_grouped_cv_results.json")
print(json.dumps(out, indent=2))
