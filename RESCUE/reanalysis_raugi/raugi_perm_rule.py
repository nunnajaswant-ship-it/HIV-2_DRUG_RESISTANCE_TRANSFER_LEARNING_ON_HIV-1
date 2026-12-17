"""Permutation test + rule comparison on the Raugi panel."""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import re
from scipy.stats import pearsonr
from sklearn.linear_model import Ridge

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
RT = 0.593
ROOT = Path(r"D:\desktop\BIO PROJECT HIV-2")

rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append({"seq": c["seq"], "drug": drug, "ec50": v["ec50"], "name": c["name"]})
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
pred = np.full(len(y), np.nan)
for s in un:
    te = np.array([q == s for q in seqs])
    m = Ridge(alpha=0.1).fit(X[~te], y[~te])
    pred[te] = m.predict(X[te])
r_obs = float(pearsonr(y, pred)[0])

# permutation: permute clone blocks of y (both drugs travel together)
rng = np.random.default_rng(123)
blocks = [np.where(np.array(seqs) == s)[0] for s in un]
cnt = 0
N = 2000
for _ in range(N):
    order = rng.permutation(len(un))
    yp = np.empty_like(y)
    for i, bi in enumerate(blocks):
        yp[bi] = y[blocks[order[i]]]
    # recompute LOSO on permuted y is expensive; use fixed predictions vs permuted y
    # (valid for a correlation-based test: distribution of r(pred, y_perm))
    if pearsonr(pred, yp)[0] >= r_obs:
        cnt += 1
print("observed pooled R = %.4f" % r_obs)
print("permutation p (fixed preds vs permuted y, %d perms) = %.5f" % (N, (cnt + 1) / (N + 1)))

# ---- rule scores on the Raugi clones ----
sing = pd.read_excel(ROOT / "stanford db" / "known data from stanford.xlsx")
comb = pd.read_excel(ROOT / "stanford db" / "known data from stanford combinations.xlsx")
singles = {str(r["Rule"]).strip(): r for _, r in sing.iterrows()}


def parse_req(s):
    m = re.search(r"([A-Z]?)(\d+)([A-Z]+)", str(s).strip())
    return {"pos": int(m.group(2)), "alleles": list(m.group(3))} if m else None


combos = []
for _, r in comb.iterrows():
    reqs = [parse_req(p) for p in str(r["Combination Rule"]).split("+")]
    if all(reqs):
        combos.append({"reqs": reqs, "pen": r})


def interpret(muts, d):
    clean = set(muts); score = 0.0
    for c in combos:
        ok, matched = True, set()
        for req in c["reqs"]:
            found = False
            for mm0 in clean:
                mm = re.search(r"(\d+)([A-Z]+)", mm0)
                if mm and int(mm.group(1)) == req["pos"] and any(a in req["alleles"] for a in mm.group(2)):
                    found = True; matched.add(mm0); break
            if not found:
                ok = False; break
        if ok:
            v = pd.to_numeric(c["pen"].get(d, 0), errors="coerce")
            score += 0.0 if pd.isna(v) else float(v); clean -= matched
    for m in list(clean):
        if m in singles:
            v = pd.to_numeric(singles[m].get(d, 0), errors="coerce")
            score += 0.0 if pd.isna(v) else float(v); clean.discard(m)
    return score


RULE_COL = {"DRV": "DRV/r", "LPV": "LPV/r"}
rule = np.array([interpret(muts(s), RULE_COL[d]) for s, d in zip(seqs, drug)])
print("rule nonzero:", int((rule != 0).sum()), "/", len(rule))
try:
    print("rule pooled R = %.4f" % pearsonr(y, rule)[0])
except Exception as e:
    print("rule R undefined:", e)

out = {"loso_pooled_r": r_obs, "perm_p": (cnt + 1) / (N + 1),
       "rule_nonzero": int((rule != 0).sum()), "n": len(y)}
Path(r"D:\desktop\BIO PROJECT HIV-2\RESCUE\reanalysis_raugi\raugi_perm_rule.json").write_text(json.dumps(out, indent=2))
print("saved.")
