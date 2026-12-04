"""Core statistics for signull.

Conventions
-----------
expression : pandas.DataFrame, rows = samples, columns = genes
phenotype  : pandas.DataFrame, rows = samples, columns = outcomes (e.g. drug LN_IC50)

The screen reports *self-contained* significance (gene-level FDR).  The
competitive null in :meth:`Screen.null` answers the other question: how well
would a random gene set of the same size do?
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

__all__ = ["bh_fdr", "Screen", "partial_spearman"]


def bh_fdr(pvals) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (flattened in, same shape out)."""
    p = np.asarray(pvals, dtype=float).ravel()
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def _p_from_rho(rho, n):
    rho = np.clip(np.asarray(rho, float), -0.999999, 0.999999)
    df = np.asarray(n, float) - 2.0
    t = rho * np.sqrt(df / (1.0 - rho ** 2))
    return 2.0 * stats.t.sf(np.abs(t), df)


def partial_spearman(x, y, covariates):
    """Spearman correlation of x and y after regressing out `covariates`.

    Parameters
    ----------
    x, y : 1-D array-like
    covariates : 2-D array-like, samples x covariates
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    Z = np.asarray(covariates, float)
    if Z.ndim == 1:
        Z = Z[:, None]
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(Z).all(1)
    if ok.sum() < 10:
        return np.nan, np.nan
    rx = stats.rankdata(x[ok])
    ry = stats.rankdata(y[ok])
    RZ = np.column_stack([stats.rankdata(Z[ok, j]) for j in range(Z.shape[1])])
    RZ = np.column_stack([np.ones(ok.sum()), RZ])
    bx, *_ = np.linalg.lstsq(RZ, rx, rcond=None)
    by, *_ = np.linalg.lstsq(RZ, ry, rcond=None)
    ex, ey = rx - RZ @ bx, ry - RZ @ by
    if ex.std() == 0 or ey.std() == 0:
        return np.nan, np.nan
    rho = float(np.corrcoef(ex, ey)[0, 1])
    return rho, float(_p_from_rho(rho, ok.sum()))


class Screen:
    """Gene x phenotype association screen.

    Parameters
    ----------
    expression : DataFrame (samples x genes)
    phenotype : DataFrame (samples x outcomes)
    min_n : minimum complete samples required for an outcome
    """

    def __init__(self, expression: pd.DataFrame, phenotype: pd.DataFrame, min_n: int = 30):
        common = expression.index.intersection(phenotype.index)
        if len(common) == 0:
            raise ValueError("expression and phenotype share no samples")
        common = [s for s in expression.index if s in set(common)]
        self.samples = pd.Index(common)
        self.expr = expression.loc[self.samples]
        pheno = phenotype.loc[self.samples]
        keep = pheno.notna().sum(0) >= min_n
        self.pheno = pheno.loc[:, keep]
        if self.pheno.shape[1] == 0:
            raise ValueError(f"no outcome passes min_n={min_n}")
        self.min_n = min_n
        self._x = self.expr.rank(axis=0).to_numpy(float)
        self._y = self.pheno.rank(axis=0).to_numpy(float)
        self._m = self.pheno.notna().to_numpy(float)
        self._y0 = np.nan_to_num(self._y)
        self._n = self._m.sum(0)

    # ------------------------------------------------------------------ core
    def _rho_block(self, gene_idx):
        X = self._x[:, gene_idx]
        X2 = X ** 2
        M, Y = self._m, self._y0
        n = self._n
        sx, sxx = X.T @ M, X2.T @ M
        sy, syy = (M * Y).sum(0), (M * Y ** 2).sum(0)
        sxy = X.T @ (Y * M)
        cov = sxy - sx * sy / n
        vx = sxx - sx ** 2 / n
        vy = syy - sy ** 2 / n
        den = np.sqrt(np.clip(vx * vy[None, :], 1e-12, None))
        return np.clip(cov / den, -1.0, 1.0)

    def stats_block(self, gene_idx):
        """rho / p / q for a subset of genes against every outcome."""
        gene_idx = np.atleast_1d(gene_idx)
        rho = self._rho_block(gene_idx)
        p = _p_from_rho(rho, self._n[None, :])
        q = bh_fdr(p)
        return {"rho": rho, "p": p, "q": q, "genes": list(self.expr.columns[gene_idx])}

    def summary(self, block, alpha: float = 0.05) -> dict:
        rho, q = block["rho"], block["q"]
        return {
            "n_tests": int(rho.size),
            "frac_sig": float((q < alpha).mean()),
            "median_abs_rho": float(np.median(np.abs(rho))),
            "q90_abs_rho": float(np.quantile(np.abs(rho), 0.90)),
            "max_abs_rho": float(np.abs(rho).max()),
        }

    # --------------------------------------------------------------- public
    def screen(self, genes=None, alpha: float = 0.05) -> pd.DataFrame:
        idx = self._index(genes)
        block = self.stats_block(idx)
        rho, p, q = block["rho"], block["p"], block["q"]
        k, d = rho.shape
        return pd.DataFrame({
            "gene": np.repeat(block["genes"], d),
            "outcome": np.tile(np.asarray(self.pheno.columns), k),
            "n": np.tile(self._n, k),
            "rho": rho.ravel(),
            "p": p.ravel(),
            "fdr": q.ravel(),
            "significant": (q < alpha).ravel(),
        })

    def null(self, k: int, n_rep: int = 200, seed: int = 0,
             ref_genes=None, match_expression: bool = True,
             alpha: float = 0.05, pool=None) -> pd.DataFrame:
        """Competitive null: repeat the whole screen on random gene sets of size k.

        ``pool`` restricts which genes may be drawn (e.g. a random reference
        panel).  ``ref_genes`` makes the expression-stratum composition of the
        random sets follow that set.
        """
        rng = np.random.default_rng(seed)
        allowed = np.ones(self.expr.shape[1], bool)
        if pool is not None:
            allowed[:] = False
            allowed[self._index(pool)] = True
        strata, counts = self._strata(ref_genes, allowed=allowed)
        rows = []
        for _ in range(n_rep):
            if match_expression and strata is not None:
                idx = self._sample_stratified(strata, counts, k, rng, allowed)
            else:
                idx = rng.choice(np.flatnonzero(allowed), size=min(k, allowed.sum()), replace=False)
            rows.append(self.summary(self.stats_block(idx), alpha=alpha))
        return pd.DataFrame(rows)

    def pair_null(self, n_rep: int = 500, seed: int = 0, pool=None) -> np.ndarray:
        """Null distribution of |rho| for random single genes (n_rep x outcomes)."""
        rng = np.random.default_rng(seed)
        pool_idx = np.arange(self.expr.shape[1]) if pool is None else self._index(pool)
        draw = rng.choice(pool_idx, size=min(n_rep, pool_idx.size), replace=False)
        return np.abs(self._rho_block(draw))

    def pair_pvalues(self, genes=None, n_rep: int = 500, seed: int = 0, pool=None):
        """ Empirical p-value of each gene x outcome |rho| against random genes. """
        idx = self._index(genes)
        obs = np.abs(self._rho_block(idx))
        null = self.pair_null(n_rep=n_rep, seed=seed, pool=pool)
        p = (1.0 + (null[:, None, :] >= obs[None, :, :]).sum(0)) / (1.0 + null.shape[0])
        return pd.DataFrame(p, index=self.expr.columns[idx], columns=self.pheno.columns)

    def calibrate(self, observed: dict, null: pd.DataFrame) -> dict:
        """Empirical p, inflation and z-score of an observed summary vs the null."""
        out = {}
        for key in ("frac_sig", "median_abs_rho", "q90_abs_rho"):
            if key not in observed or key not in null:
                continue
            obs = float(observed[key])
            arr = null[key].to_numpy(float)
            out[f"{key}_observed"] = obs
            out[f"{key}_null_median"] = float(np.median(arr))
            out[f"{key}_empirical_p"] = float((1 + np.sum(arr >= obs)) / (1 + arr.size))
            sd = arr.std(ddof=1) if arr.size > 1 else 0.0
            out[f"{key}_z"] = float((obs - arr.mean()) / sd) if sd > 0 else np.nan
        return out

    def confound(self, genes, covariates: pd.DataFrame, min_n: int = 30) -> pd.DataFrame:
        """Partial Spearman per gene x outcome controlling for covariates."""
        idx = self._index(genes)
        cov = covariates.loc[self.samples]
        rows = []
        for g_i, g in zip(idx, self.expr.columns[idx]):
            x = self.expr[g].to_numpy(float)
            for outcome in self.pheno.columns:
                y = self.pheno[outcome].to_numpy(float)
                rho, p = partial_spearman(x, y, cov.to_numpy(float))
                rows.append((g, outcome, rho, p))
        df = pd.DataFrame(rows, columns=["gene", "outcome", "rho_partial", "p_partial"])
        df["fdr_partial"] = bh_fdr(df["p_partial"].fillna(1.0))
        return df

    # -------------------------------------------------------------- helpers
    def _index(self, genes):
        if genes is None:
            return np.arange(self.expr.shape[1])
        if isinstance(genes, str):
            genes = [genes]
        pos = {g: i for i, g in enumerate(self.expr.columns)}
        missing = [g for g in genes if g not in pos]
        if missing:
            raise KeyError(f"genes not in expression matrix: {missing[:5]}")
        return np.array([pos[g] for g in genes])

    def _strata(self, ref_genes=None, n_bins: int = 10, allowed=None):
        if not hasattr(self, "_stratum"):
            mu = self.expr.mean(0)
            mu = np.log1p(np.clip(mu.to_numpy(float), 0, None))
            ranks = pd.Series(mu).rank(method="first").to_numpy()
            self._stratum = np.minimum((ranks * n_bins / mu.size).astype(int), n_bins - 1)
        if ref_genes is None:
            return None, None
        counts = np.bincount(self._stratum[self._index(ref_genes)], minlength=n_bins)
        return self._stratum, counts

    def _sample_stratified(self, strata, counts, k, rng, allowed):
        n_bins = counts.size
        want = counts / counts.sum() * k
        base = np.floor(want).astype(int)
        short = int(k - base.sum())
        if short > 0:
            order = np.argsort(-(want - base))
            base[order[:short]] += 1
        chosen = []
        for b in range(n_bins):
            members = np.flatnonzero((strata == b) & allowed)
            take = min(int(base[b]), members.size)
            if take:
                chosen.append(rng.choice(members, size=take, replace=False))
        idx = np.concatenate(chosen) if chosen else np.array([], int)
        if idx.size < k:
            rest = np.flatnonzero(allowed & ~np.isin(np.arange(strata.size), idx))
            idx = np.concatenate([idx, rng.choice(rest, size=k - idx.size, replace=False)])
        return idx[:k]
