# -*- coding: utf-8 -*-
"""Committed generator for the paired delta CI (Raugi model - HIV-2EU v4) and the
external-validation CI, from the committed inputs in this folder.

Reads:  raugi_parsed.json, raugi_pred_rows.json, external_validation.json  (same folder)
Writes: paired_bootstrap_results.json  (same folder)

Conventions: dG = RT ln(EC50 * 1e-9), RT = 0.593 (kcal/mol), matching the panel analysis.
Bootstrap: 5000 resamples, numpy default_rng(42); clone-level (49 clones for the panel;
6 clones for the external set), percentile 95% intervals.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr

HERE = Path(__file__).resolve().parent
RT = 0.593
WT = ("PQFSLWKRPVVTAYIEGQPVEVLLDTGADDSIVAGIELGNNYSPKIVGGIGGFINTKEYKNV"
      "EIEVLNKKVRATIMTGDTPINIFGRNILTSLGMSLNL")
B = 5000
SEED = 42


def muts(seq):
    return {f"{WT[i]}{i+1}{seq[i]}" for i in range(len(WT)) if WT[i] != seq[i]}


def hiv2eu(ms, drug):
    if drug == "DRV":
        return ("I50V" in ms) or ("I54M" in ms) or ({"I84V", "L90M"} <= ms)
    if drug == "LPV":
        return ("V47A" in ms) or ("I54M" in ms) or (len({"I82F", "I84V", "L90M"} & ms) >= 2)
    return False


parsed = json.loads((HERE / "raugi_parsed.json").read_text())
pred = json.loads((HERE / "raugi_pred_rows.json").read_text())["loso"]

# order check: parsed clone x drug (DRV, LPV) must match pred rows
obs_p = []
flags = []
drugs = []
clone_idx = []
for ci, c in enumerate(parsed):
    ms = muts(c["seq"])
    for d in ("DRV", "LPV"):
        if d not in c["drugs"]:
            continue
        obs_p.append(RT * math.log(c["drugs"][d]["ec50"] * 1e-9))
        flags.append(int(hiv2eu(ms, d)))
        drugs.append(d)
        clone_idx.append(ci)
obs_p = np.array(obs_p); flags = np.array(flags); drugs = np.array(drugs)
clone_idx = np.array(clone_idx)
assert len(pred) == len(obs_p) == 98, (len(pred), len(obs_p))
obs = np.array([r["obs"] for r in pred])
prd = np.array([r["pred"] for r in pred])
assert np.allclose(obs, obs_p, atol=1e-6), np.max(np.abs(obs - obs_p))

r_model = pearsonr(prd, obs)[0]
r_rule = pearsonr(flags.astype(float), obs)[0]
delta = r_model - r_rule

rng = np.random.default_rng(SEED)
clones = np.unique(clone_idx)
ds = []
for _ in range(B):
    pick = rng.choice(clones, size=len(clones), replace=True)
    ii = np.concatenate([np.where(clone_idx == c)[0] for c in pick])
    if len(np.unique(prd[ii])) < 2 or len(np.unique(flags[ii])) < 2:
        continue
    ds.append(pearsonr(prd[ii], obs[ii])[0] - pearsonr(flags[ii].astype(float), obs[ii])[0])
ds = np.array(ds)
ci_delta = [float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))]

ext = json.loads((HERE / "external_validation.json").read_text())["pairs"]
eo = np.array([p["obs_dG"] for p in ext]); ep = np.array([p["pred_dG"] for p in ext])
ecl = np.array([p["clone"] for p in ext])
r_ext = pearsonr(eo, ep)[0]
ecl_u = sorted(set(ecl))
rng = np.random.default_rng(SEED)
es = []
for _ in range(B):
    pick = rng.choice(ecl_u, size=len(ecl_u), replace=True)
    ii = np.concatenate([np.where(ecl == c)[0] for c in pick])
    if len(np.unique(ep[ii])) < 2:
        continue
    es.append(pearsonr(eo[ii], ep[ii])[0])
es = np.array(es)
ci_ext = [float(np.percentile(es, 2.5)), float(np.percentile(es, 97.5))]

out = {
    "n_rows": 98, "n_clones": 49,
    "r_model_loso": float(r_model), "r_hiv2eu_binary": float(r_rule),
    "delta_r": float(delta), "ci_delta": ci_delta,
    "p_delta_le_0": float(np.mean(ds <= 0)),
    "n_boot_valid": int(len(ds)),
    "r_external": float(r_ext), "ci_external": ci_ext,
    "n_external_clones": 6, "n_external_values": 12,
    "bootstrap": {"B": B, "seed": SEED, "resampling": "clone-level percentile bootstrap"},
}
(HERE / "paired_bootstrap_results.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
