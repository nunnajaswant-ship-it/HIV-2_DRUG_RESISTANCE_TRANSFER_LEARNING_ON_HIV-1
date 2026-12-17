import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

OUT = Path(r"D:\desktop\BIO PROJECT HIV-2\RESCUE\submissions_v2_10of10\figures")
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 300})

# ---------- Fig 3 rebuild ----------
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.4), gridspec_kw={"width_ratios": [1.35, 1]})
labs = ["Clinical\nrows", "Panel:\nunscored", "Panel:\nrule-zero", "Drugs:\nno rule"]
vals = [93.1, 83.1, 72.5, 75.0]
a.bar(range(4), vals, color=["#4c72b0", "#dd8452", "#55a868", "#c44e52"])
a.set_xticks(range(4)); a.set_xticklabels(labs, fontsize=8)
a.set_ylim(0, 100); a.set_ylabel("% of rows (or drugs)")
for i, v in enumerate(vals):
    a.text(i, v + 1.5, f"{v:.1f}", ha="center", fontsize=8)
a.set_title("Rule silence", fontsize=9.5)
a.tick_params(axis="x", length=0)

b.bar([0, 1], [5, 3], color=["#dd8452", "#55a868"])
b.set_xticks([0, 1]); b.set_xticklabels(["HIV-2EU v4", "Stanford"], fontsize=8)
b.set_ylim(0, 37); b.set_ylabel("mutations covered (of 37)")
for i, v in enumerate([5, 3]):
    b.text(i, v + 0.5, f"{v}/37", ha="center", fontsize=8)
b.set_title("Mutation coverage", fontsize=9.5)
fig.tight_layout()
fig.savefig(OUT / "fig3_coverage_audit.png")
plt.close(fig)
print("fig3 rebuilt")

# ---------- Fig 4 rebuild: delta-only with CIs ----------
fig, ax = plt.subplots(figsize=(5.8, 2.6))
labels = ["Transfer vs rule\n(grouped CV)", "Raugi model vs\nHIV-2EU v4"]
vals = np.array([-0.094, 0.224])
lo = np.array([0.161, 0.123])                   # distance down to CI low
hi = np.array([0.214, 0.141])                   # distance up to CI high
ax.barh([1, 0], vals, color=["#c44e52", "#2ca02c"], height=0.5)
ax.errorbar(vals, [1, 0], xerr=[lo, hi], fmt="none", ecolor="k", capsize=3, lw=1.3)
ax.axvline(0, color="k", lw=1)
ax.set_yticks([1, 0]); ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("ΔR (Pearson R difference), 95% CI")
for y, v in zip([1, 0], vals):
    ax.text(v + (0.03 if v > 0 else -0.03), y,
            f"{v:+.3f}", va="center", ha="left" if v > 0 else "right", fontsize=8)
ax.set_title("Where the evidence stands (ΔR only)", fontsize=9.5)
fig.tight_layout()
fig.savefig(OUT / "fig4_evidence_summary.png")
plt.close(fig)
print("fig4 rebuilt")
for f in ["fig3_coverage_audit.png", "fig4_evidence_summary.png"]:
    p = OUT / f
    print("  ", f, p.stat().st_size, "B")
