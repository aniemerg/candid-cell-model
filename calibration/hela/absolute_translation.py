"""Freeze HeLa transcript-count predictions for independent bDNA-smFISH.

The counts are a scenario from Nagaraj relative RNA abundances, not a
measurement of total transcripts. No target workbook is read by freeze.
"""
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "frozen/transcripts/stocks.csv.gz"
DATA = ROOT / "data/absolute_translation"
FROZEN = ROOT / "frozen/absolute_translation"
OUT = ROOT / "outputs/absolute_translation"
SCALES = {
    "model_580k": 580000,
    "borrowed_200k": 200000,
    "borrowed_330k": 330000,
    "capture_69752": 69752,
}


def read(path):
    with gzip.open(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
            with io.TextIOWrapper(z, newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)


def freeze():
    rows = []
    for r in read(SOURCE):
        fraction = float(r["fraction"])
        rows.append(dict(gene_symbol=r["gene_symbol"],
            ensembl_gene_id=r["source_ensembl_ids"].split(".")[0],
            fraction=fraction,
            **{name:fraction*count for name,count in SCALES.items()}))
    write(FROZEN / "forecast.csv.gz", rows)
    (FROZEN / "settings.json").write_text(json.dumps(dict(
        source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        n=len(rows), scales=SCALES,
        scale_sources={
            "model_580k":"Current Cell total mRNA assumption",
            "borrowed_200k":"Tauber et al. 2020 cites prior HeLa estimate (doi:10.1016/j.cell.2019.12.031)",
            "borrowed_330k":"Tauber et al. 2020 borrows U2OS estimate for HeLa",
            "capture_69752":"Walsh 2015 UCSD thesis, Table 3.3 adjusted 9-cell mean, related to doi:10.1039/c5lc00445d; capture bias unknown",
        },
        target="Battich et al. 2013 HeLa Kyoto bDNA-smFISH, Supplementary Table 3",
        target_doi="10.1038/nmeth.2657",
        comparison="Exact unique symbol or uniquely mapped Ensembl ID; arithmetic mean of two biological replicate spots/cell",
        metrics="Equal gene weight, positive in both replicates; Spearman, log2 MAE and RMSE. Report coverage and zeros separately. No pseudocount.",
        scale_diagnostic="Median log2 observed/predicted is descriptive only; no scale is fitted for primary scores.",
        exposure="Paper methods and aggregate study descriptions seen. No gene-level target table opened.",
    ), indent=2) + "\n")


if __name__ == "__main__":
    if sys.argv[1:] != ["freeze"]:
        raise SystemExit("Usage: python -m calibration.hela.absolute_translation freeze")
    freeze()
