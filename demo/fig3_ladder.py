"""Fig 3: hallmark audit as a z-score ladder (run after run_full.py)."""
import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = pathlib.Path(__file__).resolve().parent / "out2"
audit = pd.read_csv(OUT / "hallmark_audit.csv")
null = pd.read_csv(OUT / "null_m6a_GDSC2.csv")
res = pd.read_csv(OUT / "m6a_vs_null_by_platform.csv")
m = res[res.platform == "GDSC2"].iloc[0]
z_m6a = (m.frac_sig - null.frac_sig.mean()) / null.frac_sig.std(ddof=1)

audit = audit.sort_values("z")
labels = list(audit.set)
vals = list(audit.z)
colors = ["#c0392b" if z > 0 else "#2980b9" for z in vals]

fig, ax = plt.subplots(figsize=(6.2, 7.4))
y = np.arange(len(audit))
ax.barh(y, vals, color=colors, height=0.72)
ax.set_yticks(list(y) + [len(audit)])
ax.set_yticklabels(labels + ["m6A regulators (published panel)"], fontsize=6.5)
ax.barh([len(audit)], [z_m6a], color="#e67e22", height=0.72)
ax.axvline(0, color="black", lw=0.8)
ax.axvline(1.96, color="#7f8c8d", ls=":", lw=1)
ax.axvline(-1.96, color="#7f8c8d", ls=":", lw=1)
sig = audit[audit.empirical_p <= 0.05]
ax.set_xlabel("z-score of observed vs matched random gene sets\n(fraction of gene–drug pairs at FDR < 0.05)")
ax.set_title("50 MSigDB hallmark sets and the m6A panel, GDSC2 × CCLE", fontsize=9.5, loc="left")
for i, (lab, z, p) in enumerate(zip(labels, vals, audit.empirical_p)):
    if p <= 0.05:
        ax.text(z + (0.18 if z > 0 else -0.18), i, f"p={p:.3f}", va="center",
                ha="left" if z > 0 else "right", fontsize=5.6, color="#333")
ax.text(z_m6a + 0.18, len(audit), f"p={m.empirical_p:.2f}", va="center", fontsize=6)
ax.set_xlim(min(vals) - 1.6, max(vals) + 1.6)
fig.tight_layout()
fig.savefig(OUT / "fig3_hallmark_ladder.png", dpi=200)
print(f"m6A z={z_m6a:.2f}; significant sets: {(audit.empirical_p<=0.05).sum()} of {len(audit)}")
print(audit[audit.empirical_p <= 0.05][["set", "k", "z", "empirical_p"]].to_string(index=False))
