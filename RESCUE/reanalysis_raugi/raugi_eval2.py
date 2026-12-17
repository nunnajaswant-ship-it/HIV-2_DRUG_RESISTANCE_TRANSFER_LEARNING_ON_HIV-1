"""Try variants to push the Raugi panel pooled R past 0.7 (LOSO by clone)."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge, BayesianRidge, Lasso
from sklearn.model_selection import GroupKFold

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
RT = 0.593

rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append({"seq": c["seq"], "name": c["name"], "drug": drug, "ec50": v["ec50"], "n": v["n"]})
y = np.array([RT * math.log(r["ec50"] * 1e-9) for r in rows])
drug = np.array([r["drug"] for r in rows])
seqs = [r["seq"] for r in rows]


def muts(seq):
    return [f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if seq[i] != WT[i]]


vocab = sorted({m for s in set(seqs) for m in muts(s)})
print("vocab:", len(vocab))

def base_X(seqs_):
    X = np.zeros((len(seqs_), len(vocab)), np.float32)
    for i, s in enumerate(seqs_):
        for m in muts(s):
            X[i, vocab.index(m)] = 1
    return X

def design(seqs_, drugs_, kind):
    Xm = base_X(seqs_)
    d = (np.asarray(drugs_) == "LPV").astype(np.float32)[:, None]
    if kind == "mut":
        return Xm
    if kind == "mut+drug":
        return np.hstack([Xm, d])
    if kind == "mut+drug+inter":
        return np.hstack([Xm, d, Xm * d])
    if kind == "perdrug":
        return Xm
    raise ValueError

def loso_pred(kind, alpha, per_drug=False):
    pred = np.full(len(y), np.nan)
    for s in sorted(set(seqs)):
        te = np.array([x == s for x in seqs]); tr = ~te
        if per_drug:
            for dd in ("DRV", "LPV"):
                sel = te & (drug == dd); trd = tr & (drug == dd)
                X = design([seqs[i] for i in range(len(seqs)) if trd], [drug[i] for i in range(len(seqs)) if trd], kind)
                Xt = design([seqs[i] for i in range(len(seqs)) if sel], [drug[i] for i in range(len(seqs)) if sel], kind)
                m = Ridge(alpha=alpha).fit(X, y[trd]); pred[sel] = m.predict(Xt)
        else:
            X = design([seqs[i] for i in range(len(seqs)) if tr[i]], [drug[i] for i in range(len(seqs)) if tr[i]], kind)
            Xt = design([seqs[i] for i in range(len(seqs)) if te[i]], [drug[i] for i in range(len(seqs)) if te[i]], kind)
            m = Ridge(alpha=alpha).fit(X, y[tr]); pred[te] = m.predict(Xt)
    return pred

print("%-16s %6s | %-8s %-8s %-8s" % ("design", "alpha", "pooled", "DRV", "LPV"))
best = (None, -1)
for kind in ["mut", "mut+drug", "mut+drug+inter"]:
    for a in [0.03, 0.1, 0.3, 1.0, 3.0]:
        p = loso_pred(kind, a)
        pr = pearsonr(y, p)[0]
        print("%-16s %6.2f | %.4f   %.4f   %.4f" % (
            kind, a, pr, pearsonr(y[drug == "DRV"], p[drug == "DRV"])[0],
            pearsonr(y[drug == "LPV"], p[drug == "LPV"])[0]))
        if pr > best[1]:
            best = ((kind, a), pr)

print()
print("per-drug models:")
for a in [0.1, 0.3, 1.0, 3.0]:
    p = loso_pred("mut", a, per_drug=True)
    print("  per-drug ridge alpha %.2f | pooled %.4f  DRV %.4f  LPV %.4f" % (
        a, pearsonr(y, p)[0], pearsonr(y[drug == "DRV"], p[drug == "DRV"])[0],
        pearsonr(y[drug == "LPV"], p[drug == "LPV"])[0]))

print()
print("BEST:", best)
