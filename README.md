# signull — competitive-null calibration for gene–phenotype association screens

**Status: v0.1 skeleton** (working code + demo, not yet a submitted tool).

## The problem

A gene–phenotype screen reports, for every gene, whether its correlation with the
phenotype is significant after FDR correction. That is a *self-contained* null: "is this
gene associated?" Readers and reviewers routinely interpret it as a *competitive* claim:
"is this gene set special?" Those are different questions with different nulls
(Goeman & Bühlmann 2007), and at n ≈ 600 samples × ~300 phenotypes the self-contained
answer is **yes for almost everything** — including random gene sets.

`signull` builds the missing competitive null: it re-runs the entire screen on random
gene sets of the same size, matched on expression level, and reports what "chance" looks
like.

## What is in the repository

```
signull/          the package (core, report, CLI)
tests/            smoke tests on synthetic data
demo/run_demo.py  the analysis behind Section 3, runs in 9 s on one core
demo/fetch_data.py  rebuilds data/ from cBioPortal, Sanger and figshare
data/             the matrices behind the paper, gzipped (11 MB)
figures/          Figures 1-6 and Supplementary Figure S1
manuscript/       Word and PDF draft, LaTeX builder, number checker
```

`data/expression.csv.gz` holds 636 cell lines by 5,752 genes; `data/gdsc2_lnic50.csv.gz`,
`data/gdsc1_lnic50.csv.gz` and `data/prism_auc.csv.gz` hold the three response panels.
The demo reproduces the numbers in the paper to the third digit; small differences come
from rounding in the shipped matrices.

## Quick start

```bash
pip install -e .            # numpy, pandas, scipy
python demo/run_demo.py     # GDSC2 x CCLE demo -> demo/out/
```

```python
from signull import Screen

s = Screen(expr, pheno, min_n=30)          # samples x genes, samples x outcomes
s.screen(m6a_genes).to_csv("m6a_screen.csv")
null = s.null(k=24, n_rep=500, ref_genes=m6a_genes, pool=random_panel)
print(s.calibrate(s.summary(s.stats_block(s._index(m6a_genes))), null))
p = s.pair_pvalues(m6a_genes, n_rep=500, pool=random_panel)   # gene x outcome empirical p
conf = s.confound(m6a_genes, covariates=proliferation)         # partial Spearman
```

CLI:

```bash
python -m signull screen --expr expr.csv --pheno pheno.csv --out screen.csv
python -m signull null   --expr expr.csv --pheno pheno.csv \
       --genes METTL3,FTO,... --reps 500 --out m6a_null.csv --report r.html
```

## What the demo shows (v0.3: three screens + a 50-set audit)

Data: CCLE expression for 636 cell lines (~5,700 genes), three independent response
panels — GDSC2 (286 compounds), GDSC1 (378), PRISM Repurposing 20Q2 (1,487 compounds,
476 lines) — and a 1,394-gene background pool sampled from the transcriptome.
1,000 replicates per null.

| | GDSC2 | GDSC1 | PRISM |
|---|---|---|---|
| m6A pairs at FDR < 0.05 | 61.1% | 37.1% | 1.9% |
| random 24-gene sets, median | 56.6% | 37.3% | 1.4% |
| **m6A vs matched null** | **p = 0.28** | **p = 0.52** | **p = 0.20** |
| SLFN11–topotecan | 0.001 | – | 0.001 |
| MDM2–nutlin-3 | 0.003 | 0.001 | 0.001 |
| ERBB2–lapatinib | 0.91 (n.s.) | – | **0.001** |

The 24-point spread in the background rate across screens is the point: the fraction of
"significant" pairs is a property of the screen, not of the biology.

Audit of 50 MSigDB hallmark sets (1,000 replicates each, size- and expression-matched
null): 24/50 enriched, and the ranking is biologically sensible — EMT (z = 7.7), E2F
targets (6.9), MYC targets V1 (6.5) at the top; oxidative phosphorylation (−6.7) and
adipogenesis (−4.4) at the bottom. The m6A panel sits at **z = 0.64**.

Reading: the null is not a filter that says "nothing is real". It ranks published gene
sets the way a biologist would; the m6A drug-sensitivity panel is not among the ones that
clear it.

## Design notes / known approximations (v0.1)

1. **Ranks are computed on the full sample set**, then each outcome uses its pairwise
   complete samples. Exact pairwise ranking shifts rho by <0.01 at >95% completeness;
   fix before publication.
2. **Null pool**: the demo samples from 462 genes drawn at random from the transcriptome.
   A published run must sample from the whole expression matrix; curated positives in the
   pool inflate the null by up to a few percent.
3. **Stratified sampling** matches the expression decile composition of the reference set.
4. `empirical_p` resolution is 1/(n_rep+1): use ≥ 1,000 replicates for a paper.
5. `confound` regresses ranks (partial Spearman), one outcome at a time.

## TODO before submission

- [ ] full-transcriptome pool + expression-matched sampling on all genes
- [ ] CTRPv2 / PRISM replication (three-platform agreement)
- [ ] set-level multiple-testing across many gene sets
- [ ] vectorised confound module (currently O(genes × outcomes) loops)
- [ ] unit tests against a known-truth simulation
- [ ] docs site, Zenodo DOI, PyPI + Bioconda recipe
