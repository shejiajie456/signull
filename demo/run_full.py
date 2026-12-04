"""signull v0.2 — full run: two GDSC screens + audit of 50 MSigDB hallmark sets.

  python demo/run_full.py            # ~10-15 min
Writes demo/out2/: tables, fig2_platforms.png, fig3_hallmark.png, report.html
"""
import os
import pathlib
import sys
import time

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signull import Screen  # noqa: E402
from signull.report import write_report  # noqa: E402

DATA = pathlib.Path("/project/tmp/s5")
OUT = HERE / os.environ.get("OUTDIR", "out2")
OUT.mkdir(exist_ok=True, parents=True)
SEED = 0
REPS = int(os.environ.get("REPS", 1000))
AUDIT_REPS = int(os.environ.get("AUDIT_REPS", 200))
t0 = time.time()


def log(*a):
    print(f"[{time.time()-t0:6.0f}s]", *a, flush=True)


# ------------------------------------------------------------------ inputs
m6a = pd.read_csv(DATA / "ccle_m6a_expr.csv", index_col=0)
rnd = pd.read_csv(DATA / "ccle_big_expr.csv", index_col=0)
hm = pd.read_csv(DATA / "ccle_hm_expr.csv", index_col=0)
pc = pd.read_csv(DATA / "ccle_pc_expr.csv", index_col=0)
expr = pd.concat([m6a, rnd, hm, pc], axis=1)
expr = expr.loc[:, ~expr.columns.duplicated()]
log(f"expression: {expr.shape[0]} samples x {expr.shape[1]} genes")

hm_sets = {}
for line in open("/project/tmp/hm_sets.tsv"):
    k, v = line.rstrip("\n").split("\t")
    hm_sets[k] = [g for g in v.split(",") if g in expr.columns]
hm_sets = {k: v for k, v in hm_sets.items() if len(v) >= 15}
log(f"hallmark sets usable: {len(hm_sets)} (median size {int(np.median([len(v) for v in hm_sets.values()]))})")

m6a_genes = [g for g in m6a.columns if g in expr.columns]
tested = set(m6a_genes) | {g for v in hm_sets.values() for g in v}
POOL = [g for g in rnd.columns if g in expr.columns and g not in tested]
log(f"null pool: {len(POOL)} background genes (random transcriptome sample, tested sets removed)")

# ---------------------------------------------------------------- phenotype
def load_platform(path, matched, key_col):
    raw = pd.read_csv(path, usecols=["CELL_LINE_NAME", "DRUG_NAME", "LN_IC50"])
    raw = raw.dropna(subset=["LN_IC50"])
    raw["key"] = raw.CELL_LINE_NAME.astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
    raw["sampleId"] = raw.key.map(matched)
    raw = raw.dropna(subset=["sampleId"])
    ph = raw.pivot_table(index="sampleId", columns="DRUG_NAME", values="LN_IC50", aggfunc="mean")
    return ph

matched = (pd.read_csv(DATA / "gdsc_matched.csv", usecols=["CELL_LINE_NAME", "key", "sampleId"])
           .drop_duplicates("key").set_index("key").sampleId.to_dict())
platforms = {
    "GDSC2": load_platform(DATA / "gdsc_matched.csv", matched, "key"),
    "GDSC1": load_platform(DATA / "GDSC1_fitted.csv", matched, "key"),
}

# ------------------------------------------------------------------ analysis
rows, known_rows, strong_rows = [], [], []
for name, pheno in platforms.items():
    s = Screen(expr, pheno, min_n=30)
    log(f"{name}: {s.pheno.shape[1]} drugs, {len(s.samples)} lines")

    obs = s.summary(s.stats_block(s._index(m6a_genes)))
    null = s.null(len(m6a_genes), n_rep=REPS, seed=SEED, ref_genes=m6a_genes, pool=POOL)
    cal = s.calibrate(obs, null)
    rows.append({"platform": name, "set": "m6A", "k": len(m6a_genes),
                 "n_tests": obs["n_tests"], "frac_sig": obs["frac_sig"],
                 "null_median_frac_sig": null.frac_sig.median(),
                 "null_q95_frac_sig": null.frac_sig.quantile(.95),
                 "empirical_p": cal["frac_sig_empirical_p"],
                 "median_abs_rho": obs["median_abs_rho"],
                 "null_median_abs_rho": null.median_abs_rho.median()})
    null.to_csv(OUT / f"null_m6a_{name}.csv", index=False)

    ctrl = [g for g in ["SLFN11", "MDM2", "BRAF", "ERBB2"] if g in expr.columns]
    pp = s.pair_pvalues(ctrl, n_rep=REPS, seed=SEED, pool=POOL)
    scr = s.screen(m6a_genes + ctrl)
    for g, d in [("SLFN11", "Topotecan"), ("SLFN11", "Irinotecan"), ("SLFN11", "Camptothecin"),
                 ("MDM2", "Nutlin-3a (-)"), ("BRAF", "Dabrafenib"), ("BRAF", "PLX-4720")]:
        hit = scr.query("gene == @g and outcome == @d")
        if hit.empty:
            continue
        known_rows.append({"platform": name, "gene": g, "outcome": d, "rho": hit.rho.iloc[0],
                           "fdr": hit.fdr.iloc[0], "empirical_p": pp.loc[g, d]})

    thr = 0.30
    n_strong = (np.abs(s._rho_block(s._index(POOL))) >= thr).sum(1)
    genes_panel = m6a_genes + ctrl
    st = pd.DataFrame({"gene": genes_panel,
                       "n_strong": (np.abs(s._rho_block(s._index(genes_panel))) >= thr).sum(1)})
    st["null_pct"] = [(n_strong < n).mean() for n in st.n_strong]
    st["platform"] = name
    strong_rows.append(st)

result = pd.DataFrame(rows)
known = pd.DataFrame(known_rows)
strong = pd.concat(strong_rows)
result.to_csv(OUT / "m6a_vs_null_by_platform.csv", index=False)
known.to_csv(OUT / "known_pairs_by_platform.csv", index=False)
strong.to_csv(OUT / "strong_pairs_by_platform.csv", index=False)
log("platform analysis done")

# ------------------------------------------------------------- hallmark audit
audit = []
if True:
    s2 = Screen(expr, platforms["GDSC2"], min_n=30)
    for i, (nm, genes) in enumerate(sorted(hm_sets.items(), key=lambda kv: len(kv[1]))):
        obs = s2.summary(s2.stats_block(s2._index(genes)))
        null = s2.null(len(genes), n_rep=AUDIT_REPS, seed=SEED, ref_genes=genes, pool=POOL)
        cal = s2.calibrate(obs, null)
        audit.append({"set": nm, "k": len(genes), "frac_sig": obs["frac_sig"],
                      "null_median_frac_sig": null.frac_sig.median(),
                      "empirical_p": cal["frac_sig_empirical_p"],
                      "z": cal["frac_sig_z"],
                      "median_abs_rho": obs["median_abs_rho"],
                      "null_median_abs_rho": null.median_abs_rho.median()})
        log(f"audit {i+1}/{len(hm_sets)} {nm[:38]:38s} k={len(genes):3d} p={cal['frac_sig_empirical_p']:.3f}")
    audit = pd.DataFrame(audit).sort_values("empirical_p")
    audit.to_csv(OUT / "hallmark_audit.csv", index=False)

# -------------------------------------------------------------------- plots
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, len(platforms), figsize=(10.5, 4.0), sharey=True)
for a, (name, _) in zip(np.atleast_1d(ax), platforms.items()):
    n = pd.read_csv(OUT / f"null_m6a_{name}.csv")
    r = result[result.platform == name].iloc[0]
    a.hist(n.frac_sig, bins=30, color="#c8c8c8", edgecolor="white")
    a.axvline(n.frac_sig.median(), color="#2c3e50", ls="--", lw=1.2,
              label=f"null median {n.frac_sig.median():.0%}")
    a.axvline(r.frac_sig, color="#c0392b", lw=2, label=f"m6A {r.frac_sig:.0%}")
    a.set_title(f"{name}  (empirical p = {r.empirical_p:.2f})", fontsize=10, loc="left")
    a.set_xlabel("fraction of pairs at FDR < 0.05")
    a.legend(frameon=False, fontsize=8)
np.atleast_1d(ax)[0].set_ylabel("random 24-gene sets")
fig.tight_layout(); fig.savefig(OUT / "fig2_platforms.png", dpi=200)

if len(audit):
    fig, a = plt.subplots(figsize=(5.6, 4.6))
    sc = a.scatter(audit.null_median_frac_sig, audit.frac_sig, c=audit.k, cmap="viridis", s=28)
    lim = [0, 1]
    a.plot(lim, lim, color="#7f8c8d", ls="--", lw=1, label="no excess over random")
    m = result[result.platform == "GDSC2"].iloc[0]
    a.scatter(m.null_median_frac_sig, m.frac_sig, marker="*", s=180, c="#c0392b", label="m6A (24)")
    a.set_xlabel("random gene sets, median fraction significant")
    a.set_ylabel("observed fraction significant")
    a.set_title("50 MSigDB hallmark sets vs matched null", fontsize=10, loc="left")
    a.legend(frameon=False, fontsize=8, loc="lower right")
    fig.colorbar(sc, ax=a, label="set size")
    fig.tight_layout(); fig.savefig(OUT / "fig3_hallmark.png", dpi=200)

write_report(OUT / "report.html", "signull v0.2 — two screens + hallmark audit",
             [("m6A vs competitive null, by platform", result.round(4)),
              ("Known gene-drug pairs", known.round(4)),
              ("Strong pairs per gene (|rho|>=0.3)", strong.sort_values(["platform", "n_strong"], ascending=[True, False]).round(3)),
              ("MSigDB hallmark audit (sorted by empirical p)", audit.round(4) if len(audit) else "not run")],
             figure=OUT / "fig2_platforms.png")
log("done")
