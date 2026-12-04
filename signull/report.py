"""Minimal single-page HTML report."""
from __future__ import annotations

import base64
import html
import pathlib

import pandas as pd


def _img_tag(path):
    p = pathlib.Path(path)
    if not p.exists():
        return ""
    b64 = base64.b64encode(p.read_bytes()).decode()
    return f'<img src="data:image/png;base64,{b64}" style="max-width:100%">'


def write_report(path, title, sections, figure=None, css=""):
    """sections: list of (heading, pandas.DataFrame | str)."""
    parts = [f"<!doctype html><meta charset='utf-8'><title>{html.escape(title)}</title>",
             "<style>body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;max-width:960px;"
             "margin:2rem auto;padding:0 1rem;line-height:1.5}table{border-collapse:collapse;"
             "margin:.6rem 0 1.6rem;font-size:.9rem}th,td{border:1px solid #ddd;padding:.3rem .6rem;"
             "text-align:right}th{background:#f4f4f4}td:first-child,th:first-child{text-align:left}"
             "h1{font-size:1.5rem}h2{font-size:1.15rem;margin-top:2rem}code{background:#f4f4f4;"
             f"padding:.1rem .3rem}}{css}</style>",
             f"<h1>{html.escape(title)}</h1>"]
    if figure:
        parts.append(_img_tag(figure))
    for heading, body in sections:
        parts.append(f"<h2>{html.escape(heading)}</h2>")
        if isinstance(body, pd.DataFrame):
            parts.append(body.to_html(index=False, border=0, float_format=lambda x: f"{x:.4g}"))
        else:
            parts.append(str(body))
    pathlib.Path(path).write_text("\n".join(parts), encoding="utf-8")
    return path
