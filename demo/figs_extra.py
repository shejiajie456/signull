"""Figures: calibration under the null (Fig 3), sensitivity and label permutation (Fig 6)."""
import pathlib
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = pathlib.Path(__file__).resolve().parent / "out4"
cal = pd.read_csv(OUT / "calibration_null.csv")
sens = pd.read_csv(OUT / "sensitivity.csv")
perm = pd.read_csv(OUT / "label_permutation.csv")

# ---------------------------------------------------------------- Fig 3
fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.9))
p = np.sort(cal.empirical_p.to_numpy())
ax = axes[0]
ax.step(p, np.arange(1, len(p) + 1) / len(p), where="post", color="#c0392b", lw=1.8)
ax.plot([0, 1], [0, 1], ls="--", color="#7f8c8d", lw=1)
ax.set_xlabel("empirical p (query set drawn at random)")
ax.set_ylabel("cumulative fraction")
ax.set_title("A  Calibration: 50 random queries", loc="left", fontsize=10)
ax.text(0.03, 0.9, f"type I error at 0.05 = {(p<=0.05).mean():.2f}", fontsize=8, color="#333")

ax = axes[1]
ax.scatter(cal.null_median * 100, cal.observed * 100, s=22, color="#2c3e50", alpha=.8)
lim = [min(cal.null_median.min(), cal.observed.min()) * 100 - 3,
       max(cal.null_median.max(), cal.observed.max()) * 100 + 3]
ax.plot(lim, lim, ls="--", color="#7f8c8d", lw=1)
ax.set_xlabel("null median, % of pairs at FDR < 0.05")
ax.set_ylabel("observed, same query")
ax.set_title("B  Random queries sit on the diagonal", loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig3_calibration.png", dpi=220)

# ---------------------------------------------------------------- Fig 6
fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0), gridspec_kw={"width_ratios": [1.25, 1]})
ax = axes[0]
y = np.arange(len(sens))[::-1]
colors = ["#c0392b" if v > 0.05 else "#27ae60" for v in sens.empirical_p]
ax.scatter(sens.empirical_p, y, s=60, color=colors, zorder=3)
ax.axvline(0.05, color="#7f8c8d", ls=":", lw=1)
for yy, (s, v) in enumerate(zip(sens.setting, sens.empirical_p)):
    ax.text(v + 0.008, y[yy], f"{v:.3f}", va="center", fontsize=7.5)
ax.set_yticks(y); ax.set_yticklabels(sens.setting, fontsize=8)
ax.set_xlabel("empirical p of the m6A panel")
ax.set_title("A  Sensitivity to analyst choices", loc="left", fontsize=10)
ax.set_xlim(0, max(sens.empirical_p) * 1.25)

ax = axes[1]
ax.hist(perm.abs_rho_SLFN11_topotecan, bins=30, color="#c8c8c8", edgecolor="white")
ax.axvline(0.527, color="#c0392b", lw=2, label="observed 0.53")
ax.set_xlabel("|Spearman rho|, SLFN11 vs topotecan")
ax.set_ylabel("permuted label sets")
ax.set_title("B  Shuffling labels destroys real signal", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=8)
ax.text(0.30, ax.get_ylim()[1] * .55, "m6A significant pairs\ndrop from 61% to 0%", fontsize=7.5, color="#333")
fig.tight_layout(); fig.savefig(OUT / "fig6_sensitivity.png", dpi=220)
print("saved both")
print(sens.round(3).to_string(index=False))
