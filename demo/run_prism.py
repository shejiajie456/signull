"""Third platform: PRISM Repurposing 20Q2 (Broad), AUC, 476 cell lines."""
import pathlib, sys, time
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402

DATA = pathlib.Path("/project/tmp/s5"); OUT = HERE / "out3"; OUT.mkdir(exist_ok=True, parents=True)
SEED, REPS = 0, 1000
t0 = time.time()
log = lambda *a: print(f"[{time.time()-t0:5.0f}s]", *a, flush=True)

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

pheno = pd.read_csv("/project/tmp/prism_auc.csv", index_col=0)
s = Screen(expr, pheno, min_n=30)
log(f"PRISM: {s.pheno.shape[1]} compounds, {len(s.samples)} lines")

obs = s.summary(s.stats_block(s._index(m6a_genes)))
null = s.null(len(m6a_genes), n_rep=REPS, seed=SEED, ref_genes=m6a_genes, pool=POOL)
cal = s.calibrate(obs, null)
row = {"platform": "PRISM", "set": "m6A", "k": len(m6a_genes), "n_tests": obs["n_tests"],
       "frac_sig": obs["frac_sig"], "null_median_frac_sig": null.frac_sig.median(),
       "null_q95_frac_sig": null.frac_sig.quantile(.95), "empirical_p": cal["frac_sig_empirical_p"],
       "median_abs_rho": obs["median_abs_rho"], "null_median_abs_rho": null.median_abs_rho.median()}
pd.DataFrame([row]).to_csv(OUT / "m6a_vs_null_PRISM.csv", index=False)
null.to_csv(OUT / "null_m6a_PRISM.csv", index=False)
log("m6A:", {k: round(v, 3) for k, v in row.items() if isinstance(v, float)})

ctrl = ["SLFN11", "MDM2", "BRAF", "ERBB2"]
pp = s.pair_pvalues(ctrl, n_rep=REPS, seed=SEED, pool=POOL)
scr = s.screen(m6a_genes + ctrl)
pairs = [("SLFN11", "topotecan"), ("SLFN11", "irinotecan"), ("SLFN11", "camptothecin"),
         ("MDM2", "nutlin-3"), ("BRAF", "plx-4720"), ("ERBB2", "lapatinib")]
rows = []
for g, d in pairs:
    hit = scr.query("gene == @g and outcome == @d")
    if hit.empty:
        log("missing", g, d); continue
    rows.append({"platform": "PRISM", "gene": g, "outcome": d, "rho": hit.rho.iloc[0],
                 "fdr": hit.fdr.iloc[0], "empirical_p": pp.loc[g, d]})
known = pd.DataFrame(rows); known.to_csv(OUT / "known_pairs_PRISM.csv", index=False)
log(known.round(4).to_string(index=False))

def _ns(idx, thr=0.30): return (np.abs(s._rho_block(idx)) >= thr).sum(1)
n_null = _ns(s._index(POOL))
st = pd.DataFrame({"gene": m6a_genes + ctrl, "n_strong": _ns(s._index(m6a_genes + ctrl)), "platform": "PRISM"})
st["null_pct"] = [(n_null < n).mean() for n in st.n_strong]
st.to_csv(OUT / "strong_per_gene_PRISM.csv", index=False)
log(st.sort_values("n_strong", ascending=False).head(6).to_string(index=False))
