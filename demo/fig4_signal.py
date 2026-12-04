"""Figure: what a real signal looks like next to the m6A panel."""
import pathlib, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402

DATA = pathlib.Path("/project/tmp/s5"); OUT = HERE / "out4"
m6a = pd.read_csv(DATA / "ccle_m6a_expr.csv", index_col=0)
rnd = pd.read_csv(DATA / "ccle_big_expr.csv", index_col=0)
hm = pd.read_csv(DATA / "ccle_hm_expr.csv", index_col=0)
pc = pd.read_csv(DATA / "ccle_pc_expr.csv", index_col=0)
expr = pd.concat([m6a, rnd, hm, pc], axis=1); expr = expr.loc[:, ~expr.columns.duplicated()]
hm_sets = {}
for line in open("/project/tmp/hm_sets.tsv"):
    k, v = line.rstrip("\n").split("\t"); hm_sets[k] = [g for g in v.split(",") if g in expr.columns]
m6a_genes = [g for g in m6a.columns if g in expr.columns]
tested = set(m6a_genes) | {g for v in hm_sets.values() for g in v}
POOL = [g for g in rnd.columns if g in expr.columns and g not in tested]
gd = pd.read_csv(DATA / "gdsc_matched.csv", usecols=["sampleId", "DRUG_NAME", "LN_IC50"])
pheno = gd.pivot_table(index="sampleId", columns="DRUG_NAME", values="LN_IC50", aggfunc="mean")
s = Screen(expr, pheno, min_n=30)

emt = hm_sets["Epithelial Mesenchymal Transition"]
out = {}
for name, genes, reps in [("EMT", emt, 500), ("m6A", m6a_genes, 500)]:
    obs = s.summary(s.stats_block(s._index(genes)))
    null = s.null(len(genes), n_rep=reps, seed=21, ref_genes=genes, pool=POOL)
    cal = s.calibrate(obs, null)
    out[name] = dict(obs=obs["frac_sig"], null=null.frac_sig.to_numpy(),
                     p=cal["frac_sig_empirical_p"], k=len(genes))
    print(name, "k=%d obs=%.3f null median=%.3f p=%.4f" % (len(genes), obs["frac_sig"], null.frac_sig.median(), cal["frac_sig_empirical_p"]))
pd.DataFrame([{"set": k, "k": v["k"], "observed": v["obs"], "p": v["p"]} for k, v in out.items()]).to_csv(OUT / "signal_vs_noise.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8))
for ax, (name, v) in zip(axes, out.items()):
    ax.hist(v["null"] * 100, bins=34, color="#c8c8c8", edgecolor="white")
    ax.axvline(v["obs"] * 100, color="#c0392b", lw=2, label=f"observed {v['obs']*100:.0f}%")
    ax.set_xlabel("% of pairs at FDR < 0.05")
    ax.set_title(f"{name} ({v['k']} genes): p = {v['p']:.3f}", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
axes[0].set_ylabel("random gene sets")
fig.tight_layout(); fig.savefig(OUT / "fig4_signal_vs_noise.png", dpi=220)
print("saved")
