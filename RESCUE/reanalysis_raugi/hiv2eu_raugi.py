"""HIV-2EU v4 rule comparator on the Raugi panel (DRV, LPV).

Rules (Charpentier et al. CID 2025, HIV-2EU v4):
  Darunavir : I50V ; I54M ; I84V + L90M
  Lopinavir : V47A ; I54M ; >=2 of {I82F, I84V, L90M}

Score: binary "rule-positive" indicator; compare its correlation with
measured dG (point-biserial Pearson) to the model's R=0.780.
"""
import json, math
from pathlib import Path
from scipy.stats import pearsonr, spearmanr

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
WT = "PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNVEIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL"
RT = 0.593

def muts(seq):
    return {f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if WT[i] != seq[i]}

def hiv2eu(ms, drug):
    if drug == "DRV":
        return ("I50V" in ms) or ("I54M" in ms) or ({"I84V", "L90M"} <= ms)
    if drug == "LPV":
        return ("V47A" in ms) or ("I54M" in ms) or (len({"I82F", "I84V", "L90M"} & ms) >= 2)
    return False

ys, flags, drug = [], [], []
for c in P:
    ms = muts(c["seq"])
    for d, v in c["drugs"].items():
        ys.append(RT * math.log(v["ec50"] * 1e-9))
        flags.append(int(hiv2eu(ms, d)))
        drug.append(d)

import numpy as np
y = np.array(ys); f = np.array(flags); drug = np.array(drug)

print("HIV-2EU v4 flag counts:", {d: int(f[drug == d].sum()) for d in ("DRV", "LPV")},
      "of", {d: int((drug == d).sum()) for d in ("DRV", "LPV")})
print("corr(flag, dG) pooled: %.3f  (point-biserial Pearson)" % pearsonr(y, f)[0])
for d in ("DRV", "LPV"):
    m = drug == d
    print("  %s: R=%.3f  mean dG flag+=%.2f  flag-=%.2f" % (
        d, pearsonr(y[m], f[m])[0], y[m][f[m] == 1].mean(), y[m][f[m] == 0].mean()))
