"""Freeze Arango WT rates before independent Hochstoeger WT SLAM-seq release.

Run with python -B -m calibration.hela.rna_decay freeze, then after authorization
run the separately implemented release command. No target data are read here.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics

from runs.hela.turnover import GROWTH_H_INV
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

SOURCE = DATA / "mrna/arango_wt_half_lives.csv.gz"
DEST = FROZEN / "rna_decay"
DATA_DIR = DATA / "rna_decay"
OUTPUT = OUT / "rna_decay"
COHORTS = {
    "queuosine": ("QTRT1", "QTRT2", "QNG1", "SLC35F2", "QTMAN", "QTGAL"),
    "trna": ("TRMT1", "TRMT2A", "TRMT6", "TRMT61A", "WARS1", "YARS1", "KARS1", "AARS1", "EPRS1", "QARS1"),
    "energy": ("LDHA", "SLC2A1", "PFKP", "HK1", "HK2", "GAPDH", "PKM", "ATP5F1A", "ATP5F1B"),
    "redox": ("ALDH2", "G6PD", "GSR", "TXN", "TXNRD1", "PRDX1", "SOD1"),
    "structure": ("ACTB", "ACTG1", "TUBB", "TUBA1B", "VIM", "RPLP0", "RPS6"),
}


def freeze():
    DEST.mkdir(parents=True, exist_ok=True)
    if (DEST / "settings.json").exists():
        return verify()
    rows = read(SOURCE)
    counts = Counter(r["gene_symbol"] for r in rows if r["gene_symbol"])
    predictions = []
    for r in rows:
        symbol = r["gene_symbol"]
        if not symbol or counts[symbol] != 1 or not r["wt_half_life_h"]:
            continue
        h = float(r["wt_half_life_h"])
        if not math.isfinite(h) or h <= 0:
            continue
        cap = r["reported_at_24h_cap"] == "1"
        predictions.append(dict(gene_symbol=symbol, source_gene=r["source_gene"],
                                source_half_life_h=h, source_r2=float(r["regression_r2"]),
                                capped=int(cap), predicted_apparent_h_inv=math.log(2)/h))
    eligible = [r["predicted_apparent_h_inv"] for r in predictions if not r["capped"]]
    median = statistics.median(eligible)
    cohorts = {gene: name for name, genes in COHORTS.items() for gene in genes}
    for r in predictions:
        k = r["predicted_apparent_h_inv"]
        r.update(median_apparent_h_inv=median,
                 predicted_intrinsic_h_inv=max(0., k-GROWTH_H_INV),
                 median_intrinsic_h_inv=max(0., median-GROWTH_H_INV),
                 cohort=cohorts.get(r["gene_symbol"], "other"))
    predictions.sort(key=lambda r: r["gene_symbol"])
    write(DEST / "forecast.csv.gz", predictions)
    write_json(DEST / "settings.json", {
        "source": "Arango 2018 WT BRIC apparent half-lives, source R2 >= 0.8; 24h cap is censored",
        "target": "Hochstoeger et al. 2024 HeLa-11ht WT SLAM-seq Table S4, independent study",
        "target_context": "canonical and 5-prime TOP reporter WT clones, n=2; no KO",
        "matching": "Unique HGNC symbol in Arango and target; reject ambiguous/duplicate symbols. "
                    "Primary requires uncapped positive Arango half-life and positive finite WT target estimates.",
        "comparison": "Apparent rates ln(2)/half_life_h. Average target rates across WT clones per gene. "
                      "Equal gene weights, same matched genes for gene-specific and median predictions.",
        "growth": "No source-specific doubling rate reported for target. Primary compares apparent rates. "
                  "Conditional intrinsic = max(0, apparent - borrowed ln(2)/24.67h); do not subtract twice.",
        "target_filter": "Published R2 >= 0.75 in all conditions, pseudogenes excluded. "
                         "Selection depends on KO data too, which may bias WT coverage.",
        "baseline": "Median of unique positive uncapped Arango apparent rates, fixed before target release",
        "source_growth_h_inv": GROWTH_H_INV,
        "median_apparent_h_inv": median,
        "source_sha256": digest(SOURCE),
        "forecast_sha256": digest(DEST / "forecast.csv.gz"),
        "n_forecast": len(predictions), "n_uncapped": len(eligible),
        "exposure": "Read article methods and reported global median ~4h; no target table values inspected."
    })


def verify():
    settings = json.loads((DEST / "settings.json").read_text())
    if digest(DEST / "forecast.csv.gz") != settings["forecast_sha256"]:
        raise ValueError("Frozen forecast changed")
    return settings


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("freeze",))
    args = parser.parse_args()
    if args.action == "freeze":
        freeze()


if __name__ == "__main__":
    main()
