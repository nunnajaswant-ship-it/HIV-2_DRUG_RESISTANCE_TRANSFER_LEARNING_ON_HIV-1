"""Evaluate mutation-level models on the Raugi 2026 measured EC50 panel."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge, ElasticNet, BayesianRidge
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
RT = 0.593

rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append({"seq": c["seq"], "name": c["name"], "drug": drug,
                     "ec50": v["ec50"], "n": v["n"]})

# WT ic50: find clone with no mutations?
def muts(seq):
    return [(i + 1, WT[i], seq[i]) for i in range(len(WT)) if seq[i] != WT[i]]

print("rows:", len(rows), "unique seq:", len({r["seq"] for r in rows}))
print("WT-like clones:", [c["name"] for c in P if c["seq"] == WT][:3])
n_mut = [len(muts(s)) for s in {r["seq"] for r in rows}]
print("mutation count distribution:", {k: n_mut.count(k) for k in sorted(set(n_mut))})

y = np.array([RT * math.log(r["ec50"] * 1e-9) for r in rows])
drug = np.array([r["drug"] for r in rows])
seqs = [r["seq"] for r in rows]

# vocabulary over observed mutation types
vocab = sorted({f"{w}{p}{a}" for s in {r["seq"] for r in rows} for p, w, a in muts(s)})
print("mutation vocabulary:", len(vocab))

def featurize(seqs_):
    X = np.zeros((len(seqs_), len(vocab)), dtype=np.float32)
    for i, s in enumerate(seqs_):
        ms = {f"{w}{p}{a}" for p, w, a in muts(s)}
        for j, m in enumerate(vocab):
            if m in ms:
                X[i, j] = 1
    return X

X = featurize(seqs)

def loso(model_fn, X, y, seqs):
    pred = np.full(len(y), np.nan)
    for s in sorted(set(seqs)):
        te = np.array([x == s for x in seqs])
        if te.all():
            continue
        m = model_fn().fit(X[~te], y[~te])
        pred[te] = m.predict(X[te])
    return pred

def gkf(model_fn, X, y, seqs, k=5):
    pred = np.full(len(y), np.nan)
    for tr, te in GroupKFold(n_splits=k).split(X, y, np.array(seqs)):
        m = model_fn().fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return pred

def rep(pred, tag):
    print("%-28s pooled %.4f  DRV %.4f  LPV %.4f" % (
        tag, pearsonr(y, pred)[0],
        pearsonr(y[drug == "DRV"], pred[drug == "DRV"])[0],
        pearsonr(y[drug == "LPV"], pred[drug == "LPV"])[0]))

for name, fn in [("Ridge(1)", lambda: Ridge(alpha=1.0)),
                 ("Ridge(10)", lambda: Ridge(alpha=10.0)),
                 ("BayesRidge", lambda: BayesianRidge()),
                 ("ElasticNet(.1)", lambda: ElasticNet(alpha=0.1, l1_ratio=0.5, max_iter=5000)),
                 ("RF", lambda: RandomForestRegressor(n_estimators=300, max_depth=6,
                                                       random_state=42, n_jobs=-1))]:
    p1 = loso(fn, X, y, seqs)
    p2 = gkf(fn, X, y, seqs)
    rep(p1, name + " LOSO")
    rep(p2, name + " GKF5")
    print()

# baseline: mean per drug
pred_mean = np.array([y[drug == d].mean() for d in drug])
rep(pred_mean, "drug-mean baseline")
