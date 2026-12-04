"""Command line interface: python -m signull ..."""
from __future__ import annotations

import argparse
import sys

import pandas as pd

from .core import Screen
from .report import write_report


def _read(path, index_col=0):
    sep = "\t" if str(path).endswith((".tsv", ".txt")) else ","
    return pd.read_csv(path, sep=sep, index_col=index_col)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="signull", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("screen", help="gene-level screen with FDR")
    p.add_argument("--expr", required=True, help="samples x genes CSV/TSV")
    p.add_argument("--pheno", required=True, help="samples x outcomes CSV/TSV")
    p.add_argument("--min-n", type=int, default=30)
    p.add_argument("--out", required=True)

    p = sub.add_parser("null", help="competitive null for one gene set")
    p.add_argument("--expr", required=True)
    p.add_argument("--pheno", required=True)
    p.add_argument("--genes", required=True, help="comma separated gene list")
    p.add_argument("--reps", type=int, default=500)
    p.add_argument("--min-n", type=int, default=30)
    p.add_argument("--out", required=True)
    p.add_argument("--report")
    p.add_argument("--figure")

    args = ap.parse_args(argv)
    expr, pheno = _read(args.expr), _read(args.pheno)
    screen = Screen(expr, pheno, min_n=args.min_n)

    if args.cmd == "screen":
        df = screen.screen()
        df.to_csv(args.out, index=False)
        print(f"wrote {args.out}  ({len(df)} tests, {df.significant.mean():.1%} at FDR<0.05)")
        return 0

    genes = [g.strip() for g in args.genes.split(",") if g.strip()]
    obs = screen.summary(screen.stats_block(screen._index(genes)))
    null = screen.null(len(genes), n_rep=args.reps, ref_genes=genes)
    cal = screen.calibrate(obs, null)
    res = pd.DataFrame([{**obs, **cal}])
    res.to_csv(args.out, index=False)
    for k, v in res.iloc[0].items():
        print(f"{k:28s} {v:.4g}" if isinstance(v, float) else f"{k:28s} {v}")
    if args.report:
        write_report(args.report, f"signull: {args.genes[:60]}",
                     [("Observed vs competitive null", res)], figure=args.figure)
        print(f"report: {args.report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
