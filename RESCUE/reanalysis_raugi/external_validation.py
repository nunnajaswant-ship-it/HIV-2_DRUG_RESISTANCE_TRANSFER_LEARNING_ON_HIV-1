"""External validation: predict the 6 Raugi patient-derived clones (Table 4)."""
import json, math
from pathlib import Path
import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.linear_model import Ridge

WT = "PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNVEIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL"
RT = 0.593

# Table 3 genotypes (engineered into ROD9) and Table 4 mean EC50 (nM)
EXT = {
  "H2A059": {"muts": "V10I V33I I50V T56V I64V V71I I82F".split(),
             "DRV": 1900.0, "LPV": 2400.0},
  "H2A064": {"muts": "V10I V33I V47A V71I I82F I89V".split(),
             "DRV": 160.0, "LPV": 3000.0},
  "H2A075": {"muts": "V10I V33I I54M T56V V71I A73G I82F L99F".split(),
             "DRV": 950.0, "LPV": 2700.0},
  "H2A099": {"muts": "V47A T56V I64V".split(),
             "DRV": 320.0, "LPV": 1600.0},
  "H2A109": {"muts": "V33I V47A T56V I64V L90M".split(),
             "DRV": 1000.0, "LPV": 4100.0},
  "H2A124": {"muts": "V10I V33I I50V I64V".split(),
             "DRV": 2000.0, "LPV": 400.0},
}

P = json.loads(Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\raugi_parsed.json").read_text())
rows = []
for c in P:
    for d, v in c["drugs"].items():
        rows.append((c["seq"], d, RT * math.log(v["ec50"] * 1e-9)))
seqs = [r[0] for r in rows]; drug = np.array([r[1] for r in rows]); y = np.array([r[2] for r in rows])

def muts_of(seq):
    return [f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if WT[i] != seq[i]]

vocab = sorted({m for s in set(seqs) for m in muts_of(s)})
print("vocab (20):", len(vocab), vocab)

def X_of(seq_list, drugs):
    d = (np.asarray(drugs) == "LPV").astype(np.float32)[:, None]
    M = np.zeros((len(seq_list), len(vocab)), np.float32)
    for i, ms in enumerate(seq_list):
        for m in ms:
            if m in vocab:
                M[i, vocab.index(m)] = 1
    return np.hstack([M, d, M * d])

Xtr = X_of([muts_of(s) for s in seqs], drug)
model = Ridge(alpha=0.1).fit(Xtr, y)
print("trained on", Xtr.shape, "y mean %.3f sd %.3f" % (y.mean(), y.std()))

# build external rows
names, xs_rows, yobs, dnames = [], [], [], []
for nm, e in EXT.items():
    for dr in ("DRV", "LPV"):
        names.append(nm); dnames.append(dr)
        yobs.append(RT * math.log(e[dr] * 1e-9))
        xs_rows.append(e["muts"])
Xext = X_of(xs_rows, dnames)
pred = model.predict(Xext)

print()
print("%-8s %-4s %10s %10s" % ("clone", "drug", "observed", "predicted"))
for i in range(len(names)):
    print("%-8s %-4s %10.2f %10.2f" % (names[i], dnames[i], yobs[i], pred[i]))

yobs = np.array(yobs); pred = np.array(pred)
print()
print("external n=12: Pearson R = %.4f  Spearman = %.4f" % (pearsonr(yobs, pred)[0], spearmanr(yobs, pred)[0]))
for dr in ("DRV", "LPV"):
    m = np.array(dnames) == dr
    print("  %s: n=%d Pearson %.4f  mean obs %.2f pred %.2f" % (dr, m.sum(), pearsonr(yobs[m], pred[m])[0], yobs[m].mean(), pred[m].mean()))

# also fold change vs WT
wt_ec50 = {"DRV": 130.0, "LPV": 130.0}
obs_fc = np.array([EXT[n][d] / wt_ec50[d] for n, d in zip(names, dnames)])

out = {"n": 12, "n_clones": 6,
       "pearson_r": float(pearsonr(yobs, pred)[0]),
       "spearman": float(spearmanr(yobs, pred)[0]),
       "per_drug": {dr: float(pearsonr(yobs[np.array(dnames)==dr], pred[np.array(dnames)==dr])[0]) for dr in ("DRV","LPV")},
       "pairs": [{"clone": names[i], "drug": dnames[i], "obs_dG": float(yobs[i]), "pred_dG": float(pred[i])} for i in range(len(names))]}
Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\external_validation.json").write_text(json.dumps(out, indent=2))
print("saved external_validation.json")
