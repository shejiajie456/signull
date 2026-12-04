"""Supplementary Figure S1: pair-level null, cross-platform known pairs, proliferation attenuation."""
import pathlib, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402

DATA = pathlib.Path("/project/tmp/s5"); OUT = HERE / "out3"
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

# --- panel A: null distribution of |rho| for random genes vs topotecan
rng = np.random.default_rng(0)
draw = rng.choice(s._index(POOL), 1000, replace=False)
topo = list(s.pheno.columns).index("Topotecan")
null_abs = np.abs(s._rho_block(draw)[:, topo])
obs = float(s.screen(["SLFN11"]).query("outcome == 'Topotecan'").rho.iloc[0])

# --- panel B: known pairs across platforms
known = pd.read_csv(OUT / "known_pairs_all_platforms.csv")
canon = {"topotecan": "Topotecan", "irinotecan": "Irinotecan", "camptothecin": "Camptothecin",
         "nutlin-3": "Nutlin-3", "nutlin-3a (-)": "Nutlin-3", "plx-4720": "PLX-4720",
         "dabrafenib": "Dabrafenib", "lapatinib": "Lapatinib"}
known["drug"] = known.outcome.str.lower().map(lambda x: canon.get(x, x))
known["label"] = known.gene + "–" + known.drug
known = known.sort_values("rho")

# --- panel C: attenuation by proliferation
cc = ["MKI67", "PCNA", "CCNB1", "CCNB2", "CDK1", "CDC20", "BUB1", "AURKA", "PLK1", "TOP2A", "MCM2", "TYMS"]
prolif = ((expr[cc] - expr[cc].mean()) / expr[cc].std()).mean(axis=1)
conf = s.confound(m6a_genes, prolif.to_frame("proliferation"))
base = (s.screen(m6a_genes).groupby("gene")
        .agg(before=("rho", lambda v: np.median(np.abs(v)))).reset_index())
after = (conf.groupby("gene").agg(after=("rho_partial", lambda v: np.nanmedian(np.abs(v)))).reset_index())
att = base.merge(after, on="gene").sort_values("before")
att["attenuation"] = 1 - att["after"] / att["before"]
att.to_csv(OUT / "tableS_proliferation_attenuation.csv", index=False)

fig = plt.figure(figsize=(12.6, 4.4))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.15, 1])

ax = fig.add_subplot(gs[0])
ax.hist(null_abs, bins=40, color="#c8c8c8", edgecolor="white")
ax.axvline(abs(obs), color="#c0392b", lw=2, label=f"SLFN11 (|ρ| = {abs(obs):.2f})")
ax.set_xlabel("|Spearman ρ| vs topotecan")
ax.set_ylabel("random genes (n = 1,000)")
ax.set_title("A  Pair-level null: power is real", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=8)

ax = fig.add_subplot(gs[1])
plats = ["GDSC2", "GDSC1", "PRISM"]
colors = {"GDSC2": "#2c3e50", "GDSC1": "#2980b9", "PRISM": "#8e44ad"}
labs = list(dict.fromkeys(known.label))
for j, p in enumerate(plats):
    sub = known[known.platform == p]
    yy = [labs.index(l) + (j - 1) * 0.22 for l in sub.label]
    ax.scatter(sub.rho, yy, s=42, color=colors[p], label=p, zorder=3)
ax.axvline(0, color="black", lw=0.7)
ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs, fontsize=8)
ax.set_xlabel("Spearman ρ (negative = higher expression, more sensitive)")
ax.set_title("B  Established pairs, three screens", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=7.5, loc="upper left")

ax = fig.add_subplot(gs[2])
y = np.arange(len(att))
ax.hlines(y, att.after, att.before, color="#bdc3c7", lw=2, zorder=1)
ax.scatter(att.before, y, s=26, color="#c0392b", zorder=3, label="before")
ax.scatter(att.after, y, s=26, color="#27ae60", zorder=3, label="after controlling\nfor proliferation")
ax.set_yticks(y); ax.set_yticklabels(att.gene, fontsize=7.5)
ax.set_xlabel("median |ρ| across 286 drugs")
ax.set_title("C  Attenuation by proliferation", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=7.5, loc="lower right")
fig.tight_layout()
fig.savefig(OUT / "figS1_known_and_confound.png", dpi=220)
print("SLFN11 |rho| %.3f; null q95 %.3f; empirical p %.4f" % (abs(obs), np.quantile(null_abs, .95), (1+(null_abs>=abs(obs)).sum())/(1+len(null_abs))))
print(att.round(3).to_string(index=False))
