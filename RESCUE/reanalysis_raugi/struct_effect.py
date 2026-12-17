"""Does structure (distance to bound drug) explain the measured mutation effects?"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import Ridge

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
D = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\struct_dist.json").read_text())
dist = {r["pos"]: r for r in D}
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
RT = 0.593
import math

rows = []
for c in P:
    for drug, v in c["drugs"].items():
        rows.append((c["seq"], drug, RT * math.log(v["ec50"] * 1e-9)))

seqs = [r[0] for r in rows]; drug = np.array([r[1] for r in rows]); y = np.array([r[2] for r in rows])

def muts(seq):
    return [(i + 1, f"{WT[i]}{i+1}{seq[i]}") for i in range(len(WT)) if seq[i] != WT[i]]

# single-mutant clones only
singles = {}
for c in P:
    ms = muts(c["seq"])
    if len(ms) == 1:
        singles[ms[0][1]] = c

print("single-mutant clones:", len(singles))

def dg_of(clone, drug_):
    v = clone["drugs"][drug_]["ec50"]
    return RT * math.log(v * 1e-9)

print()
print("%-8s %6s %8s %8s %8s" % ("mutation", "dist", "dG_DRV", "dG_LPV", "diff"))
recs = []
for m, c in sorted(singles.items(), key=lambda kv: int(kv[0][1:-1])):
    pos = int(m[1:-1])
    d = dist[pos]["d_drv"]
    dg_d = dg_of(c, "DRV"); dg_l = dg_of(c, "LPV")
    recs.append((m, pos, d, dg_d, dg_l))
    print("%-8s %6.2f %8.2f %8.2f %8.2f" % (m, d, dg_d, dg_l, dg_d - dg_l))

dd = np.array([r[2] for r in recs])
dgdrv = np.array([r[3] for r in recs])
dglpv = np.array([r[4] for r in recs])
print()
print("corr(distance, dG_DRV)  Pearson %.3f Spearman %.3f" % (pearsonr(dd, dgdrv)[0], spearmanr(dd, dgdrv)[0]))
print("corr(distance, dG_LPV)  Pearson %.3f Spearman %.3f" % (pearsonr(dd, dglpv)[0], spearmanr(dd, dglpv)[0]))

# effect relative to backbone: use mean of singles as reference
ref_d = dgdrv.mean(); ref_l = dglpv.mean()
eff_d = dgdrv - ref_d
eff_l = dglpv - ref_l
print()
print("corr(distance, |effect_DRV|) Spearman %.3f" % spearmanr(dd, np.abs(eff_d))[0])
print("corr(distance, |effect_LPV|) Spearman %.3f" % spearmanr(dd, np.abs(eff_l))[0])
print("corr(distance, |drug diff|)  Spearman %.3f" % spearmanr(dd, np.abs(dgdrv - dglpv))[0])

# contact set: <=5 A to ligand (3EBZ)
contact = dd <= 5.0
print()
print("contact (<=5A, n=%d): mean dG_DRV %.2f  LPV %.2f" % (contact.sum(), dgdrv[contact].mean(), dglpv[contact].mean()))
print("distal  (>5A, n=%d): mean dG_DRV %.2f  LPV %.2f" % ((~contact).sum(), dgdrv[~contact].mean(), dglpv[~contact].mean()))
