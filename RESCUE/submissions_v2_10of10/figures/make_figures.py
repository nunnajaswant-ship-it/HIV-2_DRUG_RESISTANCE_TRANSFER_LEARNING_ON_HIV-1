# -*- coding: utf-8 -*-
"""Generate the four main-text figures at 300 dpi from committed data.

Portable: paths resolve relative to this file, i.e.
  <project or repo>/RESCUE/submissions_v2_10of10/figures/make_figures.py
reads
  <...>/RESCUE/reanalysis_raugi/raugi_pred_rows.json   (98 LOSO rows)
  <...>/RESCUE/reanalysis_raugi/external_validation.json  (12 pairs)
and writes the four PNGs into this folder.
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RAUGI = HERE.parents[1] / "reanalysis_raugi"

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 300})

# ---------- Figure 1: Raugi LOSO + external predicted vs observed ----------
los = json.loads((RAUGI / "raugi_pred_rows.json").read_text())["loso"]
ext = json.loads((RAUGI / "external_validation.json").read_text())["pairs"]

fig, ax = plt.subplots(figsize=(5.4, 5.2))
cols = {"DRV": "#1f77b4", "LPV": "#d62728"}
for d in ("DRV", "LPV"):
    o = [r["obs"] for r in los if r["drug"] == d]
    p = [r["pred"] for r in los if r["drug"] == d]
    ax.scatter(o, p, s=22, alpha=0.8, c=cols[d], label=f"LOSO, {d} (n={len(o)})")
eo = [r["obs_dG"] for r in ext]; ep = [r["pred_dG"] for r in ext]
ax.scatter(eo, ep, s=55, facecolors="none", edgecolors="k", marker="D",
           label="external, 6 clones (n=12)")
lo = min(min(r["obs"] for r in los), min(eo)); hi = max(max(r["obs"] for r in los), max(ep))
ax.plot([lo, hi], [lo, hi], "k--", lw=1)
ax.set_xlabel("observed \u0394G (kcal/mol)"); ax.set_ylabel("predicted \u0394G (kcal/mol)")
ax.text(0.03, 0.96, "LOSO pooled R = 0.780\nDRV 0.808 \u00b7 LPV 0.708\nexternal R = 0.758 (n=12)",
        transform=ax.transAxes, va="top", fontsize=8)
ax.legend(loc="lower right", fontsize=7.5, frameon=False)
fig.tight_layout(); fig.savefig(HERE / "fig1_raugi_pred_vs_observed.png"); plt.close(fig)
print("fig1 done")

# ---------- Figure 2: comparison forest ----------
rows = [
    ("Within-HIV-1 grouped CV", 0.7387, None),
    ("Zero-shot (137 rows)", 0.5163, (0.400, 0.627)),
    ("Transfer, grouped CV", 0.3789, (0.146, 0.629)),
    ("Transfer, LOSO refit", 0.5312, (0.322, 0.737)),
    ("Stanford-derived rule", 0.4724, (0.293, 0.637)),
    ("HIV-2EU v4 rule (Raugi)", 0.556, None),
    ("HIV-2EU v4 ordinal rule (80 rows)", 0.6345, (0.468, 0.777)),
    ("Raugi panel model, LOSO", 0.780, (0.687, 0.857)),
    ("External 6 clones", 0.758, (0.298, 0.938)),
]
fig, ax = plt.subplots(figsize=(6.6, 4.4))
yy = np.arange(len(rows))[::-1]
for y, (lab, r, ci) in zip(yy, rows):
    if "panel model" in lab or "External" in lab:
        c = "#2ca02c"
    elif "rule" in lab:
        c = "#999999"
    else:
        c = "#1f77b4"
    ax.plot([r], [y], "o", color=c, ms=6)
    if ci:
        ax.plot([ci[0], ci[1]], [y, y], color=c, lw=1.6)
        ax.plot([ci[0], ci[1]], [y, y], "|", color=c, ms=10)
    ax.text(1.02, y, f"{r:.3f}", ha="left", va="center", fontsize=7.5)
ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlabel("Pearson R"); ax.set_xlim(0, 1.15)
ax.axvline(0.4724, color="#999999", ls=":", lw=1)
fig.tight_layout(); fig.savefig(HERE / "fig2_benchmark_forest.png"); plt.close(fig)
print("fig2 done")

# ---------- Figure 3: coverage audit ----------
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.4), gridspec_kw={"width_ratios": [1.35, 1]})
labs = ["Clinical\nrows", "Panel:\nunscored", "Panel:\nrule-zero", "Drugs:\nno rule"]
vals = [93.1, 83.1, 72.5, 75.0]
a.bar(range(4), vals, color=["#4c72b0", "#dd8452", "#55a868", "#c44e52"])
a.set_xticks(range(4)); a.set_xticklabels(labs, fontsize=8)
a.set_ylim(0, 100); a.set_ylabel("% of rows (or drugs)")
lab_txt = ["93.1", "83.1", "72.5", "75.0 (6/8)"]
for i, v in enumerate(vals):
    a.text(i, v + 1.5, lab_txt[i], ha="center", fontsize=8)
a.tick_params(axis="x", length=0)

b.bar([0, 1], [5, 3], color=["#dd8452", "#55a868"])
b.set_xticks([0, 1]); b.set_xticklabels(["HIV-2EU v4", "Stanford"], fontsize=8)
b.set_ylim(0, 37); b.set_ylabel("mutations covered (of 37)")
for i, v in enumerate([5, 3]):
    b.text(i, v + 0.5, f"{v}/37", ha="center", fontsize=8)
fig.tight_layout(); fig.savefig(HERE / "fig3_coverage_audit.png"); plt.close(fig)
print("fig3 done")

# ---------- Figure 4: delta-only difference in R with CIs ----------
fig, ax = plt.subplots(figsize=(6.0, 2.8))
labels = ["Transfer vs Stanford rule\n(grouped CV)", "Raugi model vs HIV-2EU v4"]
vals = np.array([-0.094, 0.224])
lo = np.array([-0.255, 0.101]); hi = np.array([0.120, 0.365])
xerr = [vals - lo, hi - vals]
ax.barh([1, 0], vals, color=["#c44e52", "#2ca02c"], height=0.45)
ax.errorbar(vals, [1, 0], xerr=xerr, fmt="none", ecolor="k", capsize=3, lw=1.3)
ax.axvline(0, color="k", lw=1)
ax.set_yticks([1, 0]); ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("\u0394R (Pearson R difference), 95% CI")
ax.set_xlim(-0.42, 0.62)
for y, v, l, h in zip([1, 0], vals, lo, hi):
    ax.text(v, y + 0.34, f"{v:+.3f} (95% CI {l:.3f} to {h:.3f})",
            va="bottom", ha="center", fontsize=7.5)
fig.tight_layout(); fig.savefig(HERE / "fig4_evidence_summary.png"); plt.close(fig)
print("fig4 done")

for f in ["fig1_raugi_pred_vs_observed.png", "fig2_benchmark_forest.png",
          "fig3_coverage_audit.png", "fig4_evidence_summary.png"]:
    print("  ", f, (HERE / f).stat().st_size, "B")
