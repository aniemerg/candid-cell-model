"""Growth-corrected half-lives in the Gao et al. preprint, DMSO arm only.

Read only the two frozen accessions and whole-chain half-life column.
See ../frozen/whole-chain.md for the comparison specified before release.
"""

import csv
from hashlib import sha256
from math import isfinite, log, log2
from pathlib import Path
import re
from statistics import mean, median
import sys

import openpyxl

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13648728.1/media-1.xlsx"
DIGEST = "86e177e4da772469bf77de7b538e0c20a7450512d66f0a7c2ec53e13bf362345"
FROZEN = Path(__file__).parent.parent / "frozen/protein.csv"


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def release(path, out):
    if sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError(f"Use the frozen source {SOURCE}")
    with FROZEN.open() as stream:
        forecasts = list(csv.DictReader(stream))
    genes = {r["accession"]: r["gene"] for r in forecasts}
    targets = {a: [] for a in genes}
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = book["Sheet1"]
    rows = sheet.iter_rows(max_col=3, values_only=True)
    if next(rows) != ("Protein", "Genes", "DMSO"):
        raise ValueError("Unexpected column scheme")
    half_lives = []
    for line, (protein, names, life) in enumerate(rows, 2):
        if isinstance(life, (float, int)) and isfinite(life) and life > 0:
            half_lives.append(life)
        for accession, gene in genes.items():
            ids = {x.split("-")[0] for x in re.split(r"[;,\s]+", protein or "")}
            symbols = set(re.split(r"[;,\s]+", names or ""))
            symbols = {"QTRT2" if s == "QTRTD1" else s for s in symbols}
            if accession in ids or gene in symbols:
                targets[accession].append((line, ids, symbols, life))
    book.close()
    print(f"Vehicle data: {len(half_lives)} finite times, median {median(half_lives):.4g} h")
    coverage, scores, summary = [], [], []
    for accession, hits in targets.items():
        gene = genes[accession]
        row, value = None, None
        status = "absent" if not hits else "ambiguous or invalid"
        if len(hits) == 1:
            row, ids, names, life = hits[0]
            if ids == {accession} and names == {gene} and isfinite(life) and life > 0:
                status = "included"
                value = life
        coverage.append(
            dict(
                gene=gene,
                accession=accession,
                hits=len(hits),
                status=status,
                worksheet_row=row,
                DMSO_intrinsic_half_h=value,
            )
        )
        if value is None:
            continue
        for r in forecasts:
            if r["accession"] == accession:
                pred = float(r["half_life_h"])
                err = log2(pred / value)
                scores.append(
                    dict(
                        gene=gene,
                        accession=accession,
                        model=r["model"],
                        intrinsic_half_h=pred,
                        DMSO_intrinsic_half_h=value,
                        observed_intrinsic_h_inv=log(2) / value,
                        predicted_over_observed=pred / value,
                        signed_log2=err,
                        absolute_log2=abs(err),
                    )
                )
    for model in dict.fromkeys(r["model"] for r in forecasts):
        values = [r["absolute_log2"] for r in scores if r["model"] == model]
        summary.append(dict(model=model, n=len(values), mae_log2=mean(values) if values else None))
    out.mkdir(parents=True, exist_ok=False)
    save(out / "coverage.csv", coverage)
    if scores:
        save(out / "scores.csv", scores)
    save(out / "summary.csv", summary)


if __name__ == "__main__":
    release(Path(sys.argv[1]), Path(sys.argv[2]))
