"""Rebuild data/ from the public sources (optional: data/ already ships with the repo).

    python demo/fetch_data.py

Downloads
  * CCLE expression, cBioPortal profile ccle_broad_2019_rna_seq_mrna
  * GDSC2 and GDSC1 fitted dose response, Sanger
  * PRISM Repurposing 20Q2 secondary screen, figshare article 20564034
"""
import io
import pathlib
import re
import time
import zipfile

import numpy as np
import pandas as pd
import requests

DATA = pathlib.Path(__file__).resolve().parent.parent / "data"
DATA.mkdir(exist_ok=True)
BASE = "https://www.cbioportal.org/api"
SANGER = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5"
PRISM = "https://ndownloader.figshare.com/files/36794595"


def log(*a):
    print(*a, flush=True)


def gene_map():
    gm, page = {}, 0
    while True:
        r = requests.get(f"{BASE}/genes", params={"projection": "SUMMARY", "pageSize": 10000,
                                                  "pageNumber": page}, timeout=120)
        if not r.ok or not r.json():
            break
        for g in r.json():
            if g["entrezGeneId"] > 0:
                gm.setdefault(g["hugoGeneSymbol"], g["entrezGeneId"])
        page += 1
    log(f"gene map: {len(gm)} symbols")
    return gm


def fetch_expression(symbols, samples, outfile):
    gm = gene_map()
    inv = {gm[s]: s for s in symbols if s in gm}
    log(f"resolving {len(inv)} of {len(symbols)} symbols")
    ids = list(inv)
    rows = []
    for i in range(0, len(ids), 250):
        r = requests.post(f"{BASE}/molecular-profiles/ccle_broad_2019_rna_seq_mrna/molecular-data/fetch",
                          json={"entrezGeneIds": ids[i:i + 250], "sampleIds": samples},
                          headers={"Content-Type": "application/json"}, timeout=300)
        r.raise_for_status()
        rows += r.json()
        log(f"  expression chunk {i // 250 + 1}/{(len(ids) - 1) // 250 + 1}")
        time.sleep(0.3)
    df = pd.DataFrame(rows)
    df["gene"] = df.entrezGeneId.map(inv)
    wide = df.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
    wide.round(3).to_csv(outfile, compression="gzip")
    log("wrote", outfile, wide.shape)


def key(name):
    return re.sub(r"[^A-Z0-9]", "", str(name).upper())


def gdsc(url, matched, outfile):
    raw = pd.read_csv(url, usecols=["CELL_LINE_NAME", "DRUG_NAME", "LN_IC50"]).dropna()
    raw["sampleId"] = raw.CELL_LINE_NAME.map(lambda x: matched.get(key(x)))
    raw = raw.dropna(subset=["sampleId"])
    wide = raw.pivot_table(index="sampleId", columns="DRUG_NAME", values="LN_IC50", aggfunc="mean")
    wide.round(3).to_csv(outfile, compression="gzip")
    log("wrote", outfile, wide.shape)
    return wide


def main():
    symbols = [l.split("\t")[0] for l in open(DATA / "gene_list.txt")] if (DATA / "gene_list.txt").exists() else []
    if not symbols:
        raise SystemExit("data/gene_list.txt is missing; it lists the 5,752 symbols used in the paper")

    # sample ids from GDSC, which define the cell lines we need
    g2 = pd.read_csv(f"{SANGER}/GDSC2_fitted_dose_response_27Oct23.csv",
                     usecols=["CELL_LINE_NAME", "DRUG_NAME", "LN_IC50"]).dropna()
    names = sorted({key(x) for x in g2.CELL_LINE_NAME})
    log(f"GDSC2: {len(names)} cell lines")

    # cBioPortal sample ids look like A673_BONE; map by the leading token
    r = requests.get(f"{BASE}/studies/ccle_broad_2019/samples", params={"pageSize": 5000}, timeout=120)
    samples = [s["sampleId"] for s in r.json()]
    by_key = {}
    for s in samples:
        by_key.setdefault(key(s.split("_")[0]), s)
    matched = {k: by_key[k] for k in names if k in by_key}
    log(f"matched {len(matched)} of {len(names)} lines to CCLE")

    fetch_expression(symbols, sorted(matched.values()), DATA / "expression.csv.gz")

    g2["sampleId"] = g2.CELL_LINE_NAME.map(lambda x: matched.get(key(x)))
    g2 = g2.dropna(subset=["sampleId"])
    g2.pivot_table(index="sampleId", columns="DRUG_NAME", values="LN_IC50",
                   aggfunc="mean").round(3).to_csv(DATA / "gdsc2_lnic50.csv.gz", compression="gzip")
    log("wrote data/gdsc2_lnic50.csv.gz")

    gdsc(f"{SANGER}/GDSC1_fitted_dose_response_27Oct23.csv", matched, DATA / "gdsc1_lnic50.csv.gz")

    log("PRISM: downloading 290 MB")
    r = requests.get(PRISM, timeout=900)
    r.raise_for_status()
    prism = pd.read_csv(io.BytesIO(r.content),
                        usecols=["ccle_name", "name", "auc"], low_memory=False).dropna()
    prism["sampleId"] = prism.ccle_name.map(lambda x: matched.get(key(str(x).split("_")[0])))
    prism = prism.dropna(subset=["sampleId"])
    prism.pivot_table(index="sampleId", columns="name", values="auc",
                      aggfunc="mean").round(4).to_csv(DATA / "prism_auc.csv.gz", compression="gzip")
    log("wrote data/prism_auc.csv.gz")


if __name__ == "__main__":
    main()
