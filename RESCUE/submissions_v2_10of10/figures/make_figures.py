"""Generate the v2 figures from approved v2 numbers only."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

OUT = Path(r"D:\desktop\BIO PROJECT HIV-2\RESCUE\submissions_v2_10of10\figures")
OUT.mkdir(parents=True, exist_ok=True)
TMP = Path(r"C:\Users\nunna\AppData\Local\Temp\opencode")

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 200, "savefig.dpi": 200})

# ---------- Figure 1: Raugi LOSO + external predicted vs observed ----------
los = json.loads((TMP / "raugi_pred_rows.json").read_text())["loso"]
ext = json.loads((TMP.parent / "opencode" / "external_validation.json").read_text()) if False else None
ext = json.loads(Path(r"D:\desktop\BIO PROJECT HIV-2\RESCUE\reanalysis_raugi\external_validation.json").read_text())["pairs"]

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
ax.set_xlabel("observed ΔG (kcal/mol)"); ax.set_ylabel("predicted ΔG (kcal/mol)")
ax.set_title("Raugi panel: leave-one-clone-out and external predictions", fontsize=9.5)
ax.text(0.03, 0.96, "LOSO pooled R = 0.780\nDRV 0.808 · LPV 0.708\nexternal R = 0.758 (n=12)",
        transform=ax.transAxes, va="top", fontsize=8)
ax.legend(loc="lower right", fontsize=7.5, frameon=False)
fig.tight_layout(); fig.savefig(OUT / "fig1_raugi_pred_vs_observed.png"); plt.close(fig)
print("fig1 done")

# ---------- Figure 2: comparison forest ----------
rows = [
    ("Within-HIV-1 grouped CV", 0.7387, None),
    ("Zero-shot (137 rows)", 0.5163, (0.400, 0.627)),
    ("Transfer, grouped CV", 0.3789, (0.146, 0.629)),
    ("Transfer, LOSO refit", 0.5312, (0.322, 0.737)),
    ("Stanford-derived rule", 0.4724, (0.293, 0.637)),
    ("HIV-2EU v4 rule (Raugi)", 0.556, None),
    ("Raugi panel model, LOSO", 0.780, (0.687, 0.857)),
    ("External 6 clones", 0.758, (0.298, 0.938)),
]
fig, ax = plt.subplots(figsize=(6.4, 4.4))
yy = np.arange(len(rows))[::-1]
for y, (lab, r, ci) in zip(yy, rows):
    c = "#2ca02c" if "Raugi" in lab or "External" in lab else ("#999999" if "rule" in lab else "#1f77b4")
    ax.plot([r], [y], "o", color=c, ms=6)
    if ci:
        ax.plot([ci[0], ci[1]], [y, y], color=c, lw=1.6)
        ax.plot([ci[0], ci[1]], [y, y], "|", color=c, ms=10)
    ax.text(0.99, y, f"{r:.3f}", ha="right", va="center", fontsize=7.5, transform=ax.get_yaxis_transform())
ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlabel("Pearson R"); ax.set_xlim(0, 1.0)
ax.axvline(0.4724, color="#999999", ls=":", lw=1)
ax.set_title("Correlation by evaluation (95% CI where available)", fontsize=9.5)
fig.tight_layout(); fig.savefig(OUT / "fig2_benchmark_forest.png"); plt.close(fig)
print("fig2 done")

# ---------- Figure 3: coverage audit ----------
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"width_ratios": [1.2, 1]})
pct = [("Clinical rows\ntwelve zero", 93.1), ("Measured panel\nunscored (HIV-2EU v4)", 83.1),
       ("Measured panel\nrule-zero (Stanford)", 72.5), ("Drugs with no\nHIV-2EU protease rule", 75.0)]
a.bar(range(len(pct)), [p[1] for p in pct], color=["#4c72b0", "#dd8452", "#55a868", "#c44e52"])
a.set_xticks(range(len(pct))); a.set_xticklabels([p[0] for p in pct], fontsize=6.8)
a.set_ylim(0, 100); a.set_ylabel("%")
for i, p in enumerate(pct): a.text(i, p[1] + 1.5, f"{p[1]:.1f}", ha="center", fontsize=7)
a.set_title("Rule silence", fontsize=9)
cov = [("HIV-2EU v4", 5, 37), ("Stanford-derived", 3, 37)]
b.bar([0, 1], [c[1] for c in cov], color=["#dd8452", "#55a868"])
b.set_xticks([0, 1]); b.set_xticklabels(["HIV-2EU v4", "Stanford-derived"], fontsize=7)
b.set_ylim(0, 37); b.set_ylabel("mutations covered (of 37)")
for i, c in enumerate(cov): b.text(i, c[1] + 0.5, f"{c[1]}/37", ha="center", fontsize=7)
b.set_title("Mutation vocabulary covered", fontsize=9)
fig.tight_layout(); fig.savefig(OUT / "fig3_coverage_audit.png"); plt.close(fig)
print("fig3 done")

# ---------- Figure 4: what is and is not supported ----------
fig, ax = plt.subplots(figsize=(5.6, 2.6))
names = ["Transfer\nvs rule\n(grouped)", "Raugi model\nvs HIV-2EU v4\n(panel)", "External\nR (n=12)"]
vals = [-0.094, 0.780 - 0.556, 0.758]
cols2 = ["#c44e52", "#2ca02c", "#2ca02c"]
ax.bar(range(3), vals, color=cols2)
ax.axhline(0, color="k", lw=1)
ax.set_xticks(range(3)); ax.set_xticklabels(names, fontsize=7.5)
ax.set_ylabel("ΔR / R")
for i, v in enumerate(vals):
    ax.text(i, v + (0.02 if v >= 0 else -0.06), f"{v:+.3f}", ha="center", fontsize=8)
ax.set_title("Where the evidence stands", fontsize=9.5)
fig.tight_layout(); fig.savefig(OUT / "fig4_evidence_summary.png"); plt.close(fig)
print("fig4 done")

for f in sorted(OUT.glob("*.png")):
    print("  ", f.name, f.stat().st_size, "B")
