"""Step 4: head-to-head under the sequence-grouped split.

Aligns the Stanford-derived rule scores to the same 160 rows, then compares:
  (a) grouped GroupKFold model predictions  (saved step 3)
  (b) rule scores
and bootstraps the difference by resampling sequences.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(r"D:\desktop\BIO PROJECT HIV-2")
sys.path.insert(0, str(ROOT / "RESCUE" / "BENCHMARK"))
sys.path.insert(0, str(ROOT / "RESCUE"))
sys.path.insert(0, str(ROOT))

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

import transfer_learning as tl

COMMON_DRUGS = tl.COMMON_DRUGS

# --- rule engine, copied from head_to_head_measured.py ---------------------
HIV2_WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
           "EIEVLNKKVRATIMTGDTPINIFGRNILTALGMSLNL")
DRUG_MAP = {"ATAZANAVIR": "ATV/r", "DARUNAVIR": "DRV/r",
            "LOPINAVIR": "LPV/r", "SAQUINAVIR": "SQV/r"}
singles_x = pd.read_excel(ROOT / "stanford db" / "known data from stanford.xlsx")
combos_x = pd.read_excel(ROOT / "stanford db" / "known data from stanford combinations.xlsx")

singles = {str(r["Rule"]).strip(): r for _, r in singles_x.iterrows()}


def parse_req(s):
    m = re.search(r"([A-Z]?)(\d+)([A-Z]+)", str(s).strip())
    if not m:
        return None
    return {"pos": int(m.group(2)), "alleles": list(m.group(3))}


combos = []
for _, r in combos_x.iterrows():
    parts = str(r["Combination Rule"]).split("+")
    reqs = [parse_req(p) for p in parts]
    if all(reqs):
        combos.append({"reqs": reqs, "pen": r})


def mutations_from_seq(seq, wt):
    muts = set()
    for i, (a, b) in enumerate(zip(wt, seq)):
        if b not in "ACDEFGHIKLMNPQRSTVWY":
            continue
        if a != b:
            muts.add(f"{a}{i + 1}{b}")
    return muts


def interpret(muts, drugs):
    clean = set(muts)
    scores = {d: 0.0 for d in drugs}
    for c in combos:
        ok, matched = True, set()
        for req in c["reqs"]:
            found = False
            for m in clean:
                mm = re.search(r"(\d+)([A-Z]+)", m)
                if mm and int(mm.group(1)) == req["pos"] and any(a in req["alleles"] for a in mm.group(2)):
                    found = True; matched.add(m); break
            if not found:
                ok = False; break
        if ok:
            for d in drugs:
                v = pd.to_numeric(c["pen"].get(d, 0), errors="coerce")
                scores[d] += 0.0 if pd.isna(v) else float(v)
            clean -= matched
    for m in list(clean):
        if m in singles:
            row = singles[m]
            for d in drugs:
                v = pd.to_numeric(row.get(d, 0), errors="coerce")
                scores[d] += 0.0 if pd.isna(v) else float(v)
            clean.discard(m)
    return scores


# --- align to bundle rows ---------------------------------------------------
h1 = tl.load_hiv1_data()
h2 = tl.load_hiv2_chembl()
b = tl.Bundle("biochem", h1, h2)

cache = {}
rule_all = np.zeros(len(b.seq2))
for i in range(len(b.seq2)):
    s = b.seq2[i]
    if s not in cache:
        cache[s] = interpret(mutations_from_seq(s, HIV2_WT), sorted(set(b.drug2)))
    rule_all[i] = cache[s][b.drug2[i]]

grouped_y = np.load(r"C:\Users\nunna\AppData\Local\Temp\opencode\grouped_oof_y.npy")
grouped_p = np.load(r"C:\Users\nunna\AppData\Local\Temp\opencode\grouped_oof_p.npy")

# rebuild the pooled arrays in the same order as step 3 (drug order, bundle order)
ys, ps, rr, gg, dd = [], [], [], [], []
for drug in COMMON_DRUGS:
    m = b.drug2 == drug
    ys.append(b.y2[m]); ps.append(grouped_p[sum(len(x) for x in ys[:-1]) if ys else 0:0] if False else None)
# simpler: recompute by slicing sequentially
off = 0
ys, ps, rr, gg, dd = [], [], [], [], []
for drug in COMMON_DRUGS:
    m = b.drug2 == drug
    n = int(m.sum())
    ys.append(np.asarray(b.y2[m]))
    ps.append(grouped_p[off:off + n])
    rr.append(rule_all[m])
    gg.append(np.asarray(b.seq2[m]))
    dd += [drug] * n
    off += n

Y = np.concatenate(ys); P = np.concatenate(ps); R = np.concatenate(rr)
G = np.concatenate(gg)
assert len(Y) == 160 == len(P) == len(R)

print("=" * 74)
print("SANITY: rule R (should reproduce 0.4724 pooled)")
print("  pooled rule R = %.4f" % pearsonr(Y, R)[0])
for i, drug in enumerate(COMMON_DRUGS):
    print("    %-7s rule R=%.4f  model(grouped) R=%.4f" %
          (drug, pearsonr(ys[i], rr[i])[0], pearsonr(ys[i], ps[i])[0]))

print("=" * 74)
print("HEAD-TO-HEAD under GroupKFold-by-sequence")
m_r = pearsonr(Y, P)[0]; r_r = pearsonr(Y, R)[0]
print("  model pooled R = %.4f" % m_r)
print("  rule  pooled R = %.4f" % r_r)
print("  delta R        = %+.4f" % (m_r - r_r))

# sequence-clustered bootstrap (paired, resample sequences)
uniq = np.unique(G)
rng = np.random.default_rng(42)
diffs, mods, rules = [], [], []
for _ in range(2000):
    pick = rng.choice(uniq, size=len(uniq), replace=True)
    idx = np.concatenate([np.where(G == s)[0] for s in pick])
    if len(np.unique(Y[idx])) < 2:
        continue
    mods.append(pearsonr(Y[idx], P[idx])[0])
    rules.append(pearsonr(Y[idx], R[idx])[0])
    diffs.append(mods[-1] - rules[-1])
diffs = np.array(diffs); mods = np.array(mods); rules = np.array(rules)
print("  clustered 95%% CI model : [%.3f, %.3f]" % tuple(np.percentile(mods, [2.5, 97.5])))
print("  clustered 95%% CI rule  : [%.3f, %.3f]" % tuple(np.percentile(rules, [2.5, 97.5])))
print("  clustered 95%% CI delta : [%.3f, %.3f]" % tuple(np.percentile(diffs, [2.5, 97.5])))
print("  P(delta <= 0) = %.3f" % (np.mean(diffs <= 0)))

np.savez(r'C:\Users\nunna\AppData\Local\Temp\opencode\grouped_arrays.npz', Y=Y, P=P, R=R, G=G)
out = {
    "model_pooled_r": float(m_r), "rule_pooled_r": float(r_r),
    "delta_r": float(m_r - r_r),
    "ci_model": [float(x) for x in np.percentile(mods, [2.5, 97.5])],
    "ci_rule": [float(x) for x in np.percentile(rules, [2.5, 97.5])],
    "ci_delta": [float(x) for x in np.percentile(diffs, [2.5, 97.5])],
    "p_delta_le_0": float(np.mean(diffs <= 0)),
    "per_drug": {
        d: {"model_r": float(pearsonr(ys[i], ps[i])[0]),
            "rule_r": float(pearsonr(ys[i], rr[i])[0])}
        for i, d in enumerate(COMMON_DRUGS)},
}
Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\grouped_headtohead.json").write_text(
    json.dumps(out, indent=2), encoding="utf-8")
print("\nsaved grouped_headtohead.json")
