"""Figures 3-6 inputs: calibration under the null, sensitivity, label permutation, runtime."""
import pathlib, sys, time
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402

DATA = pathlib.Path("/project/tmp/s5"); OUT = HERE / "out4"; OUT.mkdir(exist_ok=True, parents=True)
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

gd = pd.read_csv(DATA / "gdsc_matched.csv", usecols=["sampleId", "DRUG_NAME", "LN_IC50"])
pheno = gd.pivot_table(index="sampleId", columns="DRUG_NAME", values="LN_IC50", aggfunc="mean")
s = Screen(expr, pheno, min_n=30)
log(f"screen: {len(s.samples)} lines, {expr.shape[1]} genes, {s.pheno.shape[1]} drugs, pool {len(POOL)}")

# ---------------------------------------------------------------- 1. calibration
# random 24-gene queries must produce uniform empirical p-values
rng = np.random.default_rng(11)
queries = [list(rng.choice(POOL, 24, replace=False)) for _ in range(50)]
SKIP_CAL = (OUT / "calibration_null.csv").exists() and (OUT / "calibration_null.csv").stat().st_size > 100
cal_rows = []
for i, q in enumerate(queries if not SKIP_CAL else []):
    obs = s.summary(s.stats_block(s._index(q)))
    null = s.null(24, n_rep=300, seed=1000 + i, ref_genes=q, pool=POOL)
    c = s.calibrate(obs, null)
    cal_rows.append({"rep": i, "empirical_p": c["frac_sig_empirical_p"],
                     "observed": obs["frac_sig"], "null_median": float(null.frac_sig.median())})
    if i % 10 == 0: log(f"calibration {i}/50")
if SKIP_CAL:
    cal = pd.read_csv(OUT / "calibration_null.csv")
else:
    cal = pd.DataFrame(cal_rows); cal.to_csv(OUT / "calibration_null.csv", index=False)
log("type I error at 0.05: %.3f" % (cal.empirical_p <= 0.05).mean())

# ------------------------------------------------------------- 2. sensitivity
configs = []
for B in (100, 300, 1000):
    configs.append(("B=%d" % B, dict(n_rep=B, match_expression=True, pool=POOL)))
configs.append(("no expression matching", dict(n_rep=500, match_expression=False, pool=POOL)))
configs.append(("pool = 500 genes", dict(n_rep=500, match_expression=True, pool=list(rng.choice(POOL, 500, replace=False)))))
configs.append(("pool = 1394 genes", dict(n_rep=500, match_expression=True, pool=POOL)))
sens = []
obs_m6a = s.summary(s.stats_block(s._index(m6a_genes)))
for name, cfg in configs:
    null = s.null(24, seed=7, ref_genes=m6a_genes, **cfg)
    c = s.calibrate(obs_m6a, null)
    sens.append({"setting": name, "empirical_p": c["frac_sig_empirical_p"],
                 "null_median": float(null.frac_sig.median()),
                 "null_q95": float(null.frac_sig.quantile(.95))})
    log("sensitivity:", name, round(c["frac_sig_empirical_p"], 3))
pd.DataFrame(sens).to_csv(OUT / "sensitivity.csv", index=False)

# ------------------------------------------- 3. label permutation (the wrong null)
perm = []
base = np.abs(s._rho_block(s._index(["SLFN11"]))[:, list(s.pheno.columns).index("Topotecan")])[0]
for b in range(200):
    P = s.pheno.copy()
    r2 = np.random.default_rng(5000 + b)
    for col in P.columns:
        v = P[col].to_numpy()
        P[col] = r2.permutation(v)
    sp = Screen(expr, P, min_n=30)
    st = sp.summary(sp.stats_block(sp._index(m6a_genes)))
    sl = np.abs(sp._rho_block(sp._index(["SLFN11"]))[:, list(sp.pheno.columns).index("Topotecan")])[0]
    perm.append({"frac_sig_m6a": st["frac_sig"], "abs_rho_SLFN11_topotecan": sl})
perm = pd.DataFrame(perm); perm.to_csv(OUT / "label_permutation.csv", index=False)
log("label permutation: m6A frac_sig median %.3f (observed %.3f); SLFN11-topotecan median %.3f (observed %.3f)" % (
    perm.frac_sig_m6a.median(), obs_m6a["frac_sig"], perm.abs_rho_SLFN11_topotecan.median(), base))

# ---------------------------------------------------------------- 4. runtime
timing = []
for g in (500, 2000, 5750):
    sub = expr.iloc[:, :g]
    t1 = time.time(); s2 = Screen(sub, pheno, min_n=30); df = s2.screen(); t2 = time.time()
    timing.append({"genes": g, "phenotypes": s2.pheno.shape[1], "tests": len(df), "seconds": t2 - t1})
    log("runtime", g, "genes -> %.2fs" % (t2 - t1))
for B in (100, 500, 1000):
    t1 = time.time(); s.null(24, n_rep=B, seed=3, ref_genes=m6a_genes, pool=POOL); t2 = time.time()
    timing.append({"genes": 24, "phenotypes": s.pheno.shape[1], "tests": B * 24 * s.pheno.shape[1],
                   "seconds": t2 - t1, "note": f"null B={B}"})
    log("runtime null B=%d -> %.1fs" % (B, t2 - t1))
pd.DataFrame(timing).to_csv(OUT / "runtime.csv", index=False)
log("done")
