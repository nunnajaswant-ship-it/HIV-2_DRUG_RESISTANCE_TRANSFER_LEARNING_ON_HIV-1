"""
Step 3: sequence-grouped reanalysis.
  A) GroupKFold(5) by sequence, transfer fine-tune (biochem + HIV-1 meta)
  B) Leave-one-sequence-out WITH refit (19 folds)
  C) GroupKFold biochem-only fine-tune (no meta)
  D) sequence-clustered bootstrap CI on the grouped pooled R
Same data, same model, same seed. Only the split changes.
"""
import json
import sys
import time
from pathlib import Path

ROOT = Path(r"D:\desktop\BIO PROJECT HIV-2")
sys.path.insert(0, str(ROOT / "RESCUE" / "BENCHMARK"))
sys.path.insert(0, str(ROOT / "RESCUE"))
sys.path.insert(0, str(ROOT))

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

import transfer_learning as tl
import transfer_learning_v2 as v2
from transfer_learning import (build_fast_model, evaluate_predictions,
                               group_kfold_oof, pretrain_hiv1)

COMMON_DRUGS = tl.COMMON_DRUGS
SEED = tl.RANDOM_SEED
OUT = Path(r"C:\Users\nunna\AppData\Local\Temp\opencode\grouped_results.json")


def grouped_transfer(bundle, model="T4_RF", with_meta=True, n_splits=5):
    """Per-drug GroupKFold by sequence. Returns per-drug + pooled."""
    hiv1_models, _ = pretrain_hiv1(bundle, model)
    res, pooled_t, pooled_p, pooled_g = {}, [], [], []
    for drug in COMMON_DRUGS:
        mask = bundle.drug2 == drug
        X2d, y2d, g2 = bundle.X2[mask], bundle.y2[mask], bundle.seq2[mask]
        if with_meta:
            zs = np.ravel(hiv1_models[drug].predict(X2d)).reshape(-1, 1)
            X = np.hstack([X2d, zs]).astype(np.float32)
        else:
            X = X2d
        oof_t, oof_p = group_kfold_oof(X, y2d, g2,
                                       lambda: build_fast_model(model),
                                       n_splits=n_splits, seed=SEED)
        res[drug] = evaluate_predictions(oof_t, oof_p)
        # keep group label for bootstrap
        # group_kfold_oof returns in original subset order
        pooled_t.extend(oof_t.tolist()); pooled_p.extend(oof_p.tolist())
        pooled_g.extend(list(g2))
    res["MEAN"] = evaluate_predictions(pooled_t, pooled_p)
    return res, pooled_t, pooled_p, pooled_g


def loso_refit(bundle, model="T4_RF", with_meta=True):
    """Leave-one-sequence-out with retraining: 19 folds per drug."""
    hiv1_models, _ = pretrain_hiv1(bundle, model)
    out = {}
    pooled_t, pooled_p = [], []
    for drug in COMMON_DRUGS:
        mask = bundle.drug2 == drug
        X2d, y2d, g2 = bundle.X2[mask], bundle.y2[mask], bundle.seq2[mask]
        if with_meta:
            zs = np.ravel(hiv1_models[drug].predict(X2d)).reshape(-1, 1)
            X = np.hstack([X2d, zs]).astype(np.float32)
        else:
            X = X2d
        pred = np.full(len(y2d), np.nan)
        for g in np.unique(g2):
            te = g2 == g
            tr = ~te
            m = build_fast_model(model)
            m.fit(X[tr], y2d[tr])
            pred[te] = m.predict(X[te])
        ok = np.isfinite(pred)
        out[drug] = evaluate_predictions(y2d[ok], pred[ok])
        pooled_t.extend(y2d[ok].tolist()); pooled_p.extend(pred[ok].tolist())
    out["MEAN"] = evaluate_predictions(pooled_t, pooled_p)
    return out


def cluster_boot_ci(t, p, g, n_boot=2000, seed=42):
    """Sequence-clustered bootstrap percentile CI for pooled Pearson R."""
    t = np.asarray(t); p = np.asarray(p); g = np.asarray(g)
    uniq = np.unique(g)
    rng = np.random.default_rng(seed)
    rs = []
    for _ in range(n_boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([np.where(g == gg)[0] for gg in pick])
        if len(np.unique(t[idx])) < 2:
            continue
        rs.append(np.corrcoef(t[idx], p[idx])[0, 1])
    rs = np.array(rs)
    return float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))


def show(name, r):
    print("%s" % name)
    print("   MEAN R = %.4f   n=%d" % (r["MEAN"]["pearson_r"], r["MEAN"]["n"]))
    for d in COMMON_DRUGS:
        if r.get(d):
            print("     %-7s R=%.4f" % (d, r[d]["pearson_r"]))


h1 = tl.load_hiv1_data()
h2 = tl.load_hiv2_chembl()
b = tl.Bundle("biochem", h1, h2)

archive = {}

print("=" * 74)
print("A) GroupKFold(5) by sequence — transfer fine-tune (biochem + meta)")
t0 = time.time()
grp, pt, pp, pg = grouped_transfer(b, with_meta=True)
show("A", grp)
lo, hi = cluster_boot_ci(pt, pp, pg)
print("   sequence-clustered 95%% CI: [%.3f, %.3f]  (%.0fs)" % (lo, hi, time.time()-t0))
archive["grouped_transfer"] = {"mean_r": grp["MEAN"]["pearson_r"],
                               "per_drug": {d: grp[d]["pearson_r"] for d in COMMON_DRUGS},
                               "ci_cluster": [lo, hi]}
np.save(OUT.parent / "grouped_oof_y.npy", np.array(pt))
np.save(OUT.parent / "grouped_oof_p.npy", np.array(pp))

print("=" * 74)
print("B) Leave-one-sequence-out WITH refit — transfer fine-tune")
t0 = time.time()
loso = loso_refit(b, with_meta=True)
show("B", loso)
print("   (%.0fs)" % (time.time()-t0))
archive["loso_refit"] = {"mean_r": loso["MEAN"]["pearson_r"],
                         "per_drug": {d: loso[d]["pearson_r"] for d in COMMON_DRUGS}}

print("=" * 74)
print("C) GroupKFold(5) by sequence — biochem only (no meta)")
t0 = time.time()
grp0, pt0, pp0, pg0 = grouped_transfer(b, with_meta=False)
show("C", grp0)
print("   (%.0fs)" % (time.time()-t0))
archive["grouped_biochem_only"] = {"mean_r": grp0["MEAN"]["pearson_r"],
                                   "per_drug": {d: grp0[d]["pearson_r"] for d in COMMON_DRUGS}}

print("=" * 74)
print("D) LOSO refit — biochem only (no meta)")
t0 = time.time()
loso0 = loso_refit(b, with_meta=False)
show("D", loso0)
print("   (%.0fs)" % (time.time()-t0))
archive["loso_biochem_only"] = {"mean_r": loso0["MEAN"]["pearson_r"],
                                "per_drug": {d: loso0[d]["pearson_r"] for d in COMMON_DRUGS}}

OUT.write_text(json.dumps(archive, indent=2), encoding="utf-8")
print()
print("saved", OUT)
