"""Assemble final tables and figures from out3/ (run after run_full.py + run_prism.py)."""
import pathlib
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = pathlib.Path(__file__).resolve().parent / "out3"

# ---------------------------------------------------------------- tables
plats = pd.concat([pd.read_csv(OUT / "m6a_vs_null_by_platform.csv"),
                   pd.read_csv(OUT / "m6a_vs_null_PRISM.csv")], ignore_index=True)
plats.to_csv(OUT / "m6a_vs_null_all_platforms.csv", index=False)
known = pd.concat([pd.read_csv(OUT / "known_pairs_by_platform.csv"),
                   pd.read_csv(OUT / "known_pairs_PRISM.csv")], ignore_index=True)
known.to_csv(OUT / "known_pairs_all_platforms.csv", index=False)
strong = pd.concat([pd.read_csv(OUT / "strong_pairs_by_platform.csv"),
                    pd.read_csv(OUT / "strong_per_gene_PRISM.csv")], ignore_index=True)
strong.to_csv(OUT / "strong_pairs_all_platforms.csv", index=False)

# ---------------------------------------------------------------- fig 2
order = ["GDSC2", "GDSC1", "PRISM"]
fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.9))
for ax, name in zip(axes, order):
    n = pd.read_csv(OUT / f"null_m6a_{name}.csv")
    r = plats[plats.platform == name].iloc[0]
    ax.hist(n.frac_sig * 100, bins=30, color="#c8c8c8", edgecolor="white")
    ax.axvline(n.frac_sig.median() * 100, color="#2c3e50", ls="--", lw=1.2,
               label=f"random 24 genes\nmedian {n.frac_sig.median()*100:.1f}%")
    ax.axvline(r.frac_sig * 100, color="#c0392b", lw=2, label=f"m6A {r.frac_sig*100:.1f}%")
    ax.set_title(f"{name}  ·  p = {r.empirical_p:.2f}", fontsize=10, loc="left")
    ax.set_xlabel("% of pairs at FDR < 0.05")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
axes[0].set_ylabel("random 24-gene sets")
fig.tight_layout(); fig.savefig(OUT / "fig2_platforms.png", dpi=220)

# ---------------------------------------------------------------- fig 3
audit = pd.read_csv(OUT / "hallmark_audit.csv")
null = pd.read_csv(OUT / "null_m6a_GDSC2.csv")
m = plats[plats.platform == "GDSC2"].iloc[0]
z_m6a = (m.frac_sig - null.frac_sig.mean()) / null.frac_sig.std(ddof=1)

audit = audit.sort_values("z")
fig, ax = plt.subplots(figsize=(6.4, 7.6))
y = np.arange(len(audit))
ax.barh(y, audit.z, color=["#c0392b" if z > 0 else "#2980b9" for z in audit.z], height=0.72)
ax.barh([len(audit)], [z_m6a], color="#e67e22", height=0.72)
ax.set_yticks(list(y) + [len(audit)])
ax.set_yticklabels(list(audit.set) + ["m6A regulators (published panel)"], fontsize=6.5)
ax.axvline(0, color="black", lw=0.8)
for v in (-1.96, 1.96):
    ax.axvline(v, color="#7f8c8d", ls=":", lw=1)
for i, (z, p) in enumerate(zip(audit.z, audit.empirical_p)):
    if p <= 0.05:
        ax.text(z + (0.15 if z > 0 else -0.15), i, f"{p:.3f}", va="center",
                ha="left" if z > 0 else "right", fontsize=5.4, color="#333")
ax.text(z_m6a + 0.15, len(audit), f"p={m.empirical_p:.2f}", va="center", fontsize=6)
ax.set_xlabel("z-score vs expression- and size-matched random gene sets\n(fraction of gene–drug pairs at FDR < 0.05)")
ax.set_title(f"{len(audit)} MSigDB hallmark sets and the m6A panel — GDSC2 × CCLE", fontsize=9.5, loc="left")
ax.set_xlim(audit.z.min() - 1.5, audit.z.max() + 1.5)
fig.tight_layout(); fig.savefig(OUT / "fig3_hallmark_ladder.png", dpi=220)

print(plats[["platform", "frac_sig", "null_median_frac_sig", "empirical_p"]].round(4).to_string(index=False))
print("\nm6A z = %.2f" % z_m6a)
print(f"significant hallmark sets: {(audit.empirical_p<=0.05).sum()}/{len(audit)}")
print(audit.sort_values("z", ascending=False).head(5)[["set","z","empirical_p"]].round(3).to_string(index=False))
