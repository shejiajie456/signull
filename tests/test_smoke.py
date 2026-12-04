"""Smoke tests: known-truth simulation."""
import sys
import pathlib

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from signull import Screen, bh_fdr  # noqa: E402


def _sim(n=200, g=120, d=20, seed=0):
    rng = np.random.default_rng(seed)
    expr = pd.DataFrame(rng.normal(size=(n, g)),
                        index=[f"s{i}" for i in range(n)],
                        columns=[f"g{j}" for j in range(g)])
    pheno = pd.DataFrame(rng.normal(size=(n, d)),
                         index=expr.index,
                         columns=[f"d{j}" for j in range(d)])
    pheno["d0"] = expr["g0"] * 0.8 + rng.normal(scale=0.6, size=n)   # planted signal
    return expr, pheno


def test_bh_fdr_monotone():
    q = bh_fdr([0.001, 0.01, 0.2, 0.9])
    assert np.all(np.diff(q) >= -1e-12)
    assert 0 <= q.min() and q.max() <= 1


def test_screen_finds_planted_signal():
    expr, pheno = _sim()
    s = Screen(expr, pheno, min_n=30)
    df = s.screen(["g0"])
    hit = df[df.outcome == "d0"].iloc[0]
    assert hit.rho > 0.6 and hit.fdr < 1e-3


def test_null_runs_and_is_calibrated():
    expr, pheno = _sim()
    s = Screen(expr, pheno, min_n=30)
    null = s.null(k=5, n_rep=50, seed=1)
    assert len(null) == 50
    assert 0 <= null.frac_sig.median() <= 0.5      # not everything is significant here
    obs = s.summary(s.stats_block(s._index(["g0"])))
    cal = s.calibrate(obs, s.null(k=1, n_rep=50, seed=2, match_expression=False))
    assert 0 < cal["median_abs_rho_empirical_p"] <= 1


def test_confound_removes_shared_driver():
    rng = np.random.default_rng(3)
    n = 200
    driver = rng.normal(size=n)
    x = driver + rng.normal(scale=0.1, size=n)
    y = driver + rng.normal(scale=0.1, size=n)
    expr = pd.DataFrame({"g0": x}, index=[f"s{i}" for i in range(n)])
    pheno = pd.DataFrame({"d0": y}, index=expr.index)
    s = Screen(expr, pheno, min_n=30)
    before = s.screen(["g0"]).rho.iloc[0]
    after = s.confound(["g0"], pd.DataFrame({"driver": driver}, index=expr.index)).rho_partial.iloc[0]
    assert before > 0.9 and abs(after) < 0.3
