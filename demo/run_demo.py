"""Self-contained demo: the m6A panel against its competitive null in GDSC2 x CCLE.

    python demo/run_demo.py

Reads data/expression.csv.gz (636 cell lines, 5,752 genes) and data/gdsc2_lnic50.csv.gz
(286 compounds), writes demo/out/. These are the matrices behind the paper, so the
numbers printed here match Section 3 of the manuscript.
"""
import os
import pathlib
import sys

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402

DATA = pathlib.Path(os.environ.get("SIGNULL_DATA", HERE.parent / "data"))
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

expr = pd.read_csv(DATA / "expression.csv.gz", index_col=0)
pheno = pd.read_csv(DATA / "gdsc2_lnic50.csv.gz", index_col=0)
sets = {}
for line in open(DATA / "hallmark_sets.tsv"):
    name, genes = line.rstrip("\n").split("\t")
    sets[name] = [g for g in genes.split(",") if g in expr.columns]

m6a = ["ALKBH5", "CBLL1", "FTO", "HNRNPA2B1", "HNRNPC", "IGF2BP1", "IGF2BP2", "IGF2BP3",
       "METTL14", "METTL16", "METTL3", "METTL5", "NOP2", "NSUN2", "RBM15", "VIRMA",
       "WTAP", "YTHDC1", "YTHDC2", "YTHDF1", "YTHDF2", "YTHDF3", "ZC3H13", "ZCCHC4"]
m6a = [g for g in m6a if g in expr.columns]
POOL = [g for g in expr.columns if g not in m6a
        and g not in {x for v in sets.values() for x in v}]

s = Screen(expr, pheno, min_n=30)
print(f"{len(s.samples)} cell lines, {expr.shape[1]} genes, {s.pheno.shape[1]} compounds, "
      f"{len(POOL)} background genes")

obs = s.summary(s.stats_block(s._index(m6a)))
null = s.null(len(m6a), n_rep=1000, seed=0, ref_genes=m6a, pool=POOL)
cal = s.calibrate(obs, null)
print(f"m6A: {obs['frac_sig']:.1%} of pairs at FDR < 0.05, null median "
      f"{null.frac_sig.median():.1%}, empirical p = {cal['frac_sig_empirical_p']:.3f}")

known = [("SLFN11", "Topotecan"), ("MDM2", "Nutlin-3a (-)")]
pp = s.pair_pvalues([g for g, _ in known], n_rep=1000, seed=0, pool=POOL)
for g, d in known:
    rho = s.screen([g]).query("outcome == @d").rho.iloc[0]
    print(f"  {g}-{d}: rho = {rho:+.2f}, empirical p = {pp.loc[g, d]:.3f}")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(4.6, 3.6))
ax.hist(null.frac_sig * 100, bins=28, color="#c8c8c8", edgecolor="white")
ax.axvline(null.frac_sig.median() * 100, color="#2c3e50", ls="--", lw=1.2,
           label=f"random 24-gene sets ({null.frac_sig.median():.0%})")
ax.axvline(obs["frac_sig"] * 100, color="#c0392b", lw=2,
           label=f"m6A ({obs['frac_sig']:.0%})")
ax.set_xlabel("% of pairs at FDR < 0.05")
ax.set_ylabel("random sets")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "demo_null.png", dpi=200)
print("wrote", OUT / "demo_null.png")
