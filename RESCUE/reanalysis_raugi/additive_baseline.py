# -*- coding: utf-8 -*-
"""Additive-only comparator on the Raugi 2026 panel (no mutation x drug interactions).

Reads raugi_parsed.json (same folder), writes additive_baseline.json (same folder).
Design: 20 mutation indicators + drug indicator (21 features); Ridge(alpha=0.1);
leave-one-clone-out over 49 clones (98 rows); pooled Pearson R.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge

HERE = Path(__file__).resolve().parent
RT = 0.593
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")

P = json.loads((HERE / "raugi_parsed.json").read_text())
rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append({"seq": c["seq"], "drug": drug, "ec50": v["ec50"]})
y = np.array([RT * math.log(r["ec50"] * 1e-9) for r in rows])
drug = np.array([r["drug"] for r in rows])
seqs = np.array([r["seq"] for r in rows])
un = sorted(set(seqs))


def muts(seq):
    return [f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if seq[i] != WT[i]]


vocab = sorted({m for s in un for m in muts(s)})
vi = {m: i for i, m in enumerate(vocab)}
M = np.zeros((len(seqs), len(vocab)), np.float32)
for i, s in enumerate(seqs):
    for m in muts(s):
        M[i, vi[m]] = 1
d = (drug == "LPV").astype(np.float32)[:, None]
X = np.hstack([M, d])

pred = np.full(len(y), np.nan)
for s in un:
    te = seqs == s
    m = Ridge(alpha=0.1).fit(X[~te], y[~te])
    pred[te] = m.predict(X[te])

out = {
    "model": "additive-only Ridge(alpha=0.1), mutation indicators + drug indicator, no interactions",
    "n_features": int(X.shape[1]),
    "n_rows": int(len(y)), "n_clones": int(len(un)),
    "loso_pooled_r": float(pearsonr(y, pred)[0]),
    "loso_drv_r": float(pearsonr(y[drug == "DRV"], pred[drug == "DRV"])[0]),
    "loso_lpv_r": float(pearsonr(y[drug == "LPV"], pred[drug == "LPV"])[0]),
}
(HERE / "additive_baseline.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
