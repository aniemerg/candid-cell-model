#!/usr/bin/env python3
"""Build a per-pair human transcriptional-regulation table for target loci.

Reads public source-only report files (CollecTRI2/ExTRI2, TRRUST, GENCODE 50
symbols) from a directory and writes pairs.tsv.gz: one row per distinct
pair_id with verbatim per-source direction reports, per-source row/reference
counts, versioned endpoint gene ids and an exact case-sensitive symbol
mapping status per endpoint. Directions are reported verbatim; no net sign,
study reconciliation across identifier types, symbol normalisation or
imputation is performed.
"""

from __future__ import annotations

import csv
import gzip
import io
import sys
from pathlib import Path

EXDIR = "regulation_collectri2"
TRRUST = "regulation_trrust"
GENES = "genes"
OUTNAME = "pairs.tsv.gz"

OUT_COLUMNS = [
    "pair_id",
    "regulator",
    "target",
    "collectri2_directions",
    "trrust_directions",
    "collectri2_n_rows",
    "trrust_n_rows",
    "extri_refs",
    "trrust_refs",
    "regulator_gene_ids",
    "target_gene_ids",
    "regulator_symbol_mapping",
    "target_symbol_mapping",
]


def read(directory, name):
    with gzip.open(directory / f"{name}.tsv.gz", "rt", encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def joined(values):
    return ";".join(sorted(set(values) - {""}))


def mapping_status(ids):
    return "unmatched" if not ids else ("unique" if len(ids) == 1 else "multiple")


def build(directory):
    genes = {}
    for row in read(directory, GENES):
        if row["symbol"]:
            genes.setdefault(row["symbol"], set()).add(row["gene_id"])

    # The source directions are already pair-level summaries. Repeated
    # references and their original signs remain in the source tables.
    labels = {}
    sources = []
    for source, field, separator in ((EXDIR, "extri_refs", "|"), (TRRUST, "references", ";")):
        data = {}
        for row in read(directory, source):
            key = row["pair_id"]
            pair = row["regulator"], row["target"]
            if not key or labels.setdefault(key, pair) != pair:
                raise ValueError(f"Cannot disambiguate {key!r}")
            data.setdefault(key, []).append((row["direction"], row[field].split(separator)))
        sources.append(data)

    with open(directory / OUTNAME, "wb") as raw, gzip.GzipFile(
        fileobj=raw, mode="wb", mtime=0, filename=""
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(OUT_COLUMNS)
        unique = 0
        for key, (regulator, target) in sorted(labels.items(), key=lambda kv: kv[1]):
            rows = [table.get(key, ()) for table in sources]
            endpoints = [genes.get(g, ()) for g in (regulator, target)]
            unique += all(len(ids) == 1 for ids in endpoints)
            writer.writerow((key, regulator, target,
                             *(joined(d for d, _ in group) for group in rows),
                             *map(len, rows),
                             *(joined(r for _, refs in group for r in refs) for group in rows),
                             *map(joined, endpoints), *map(mapping_status, endpoints)))
    print(f"{len(labels)} pairs, {unique} with unique matches at both ends")


if __name__ == "__main__":
    build(Path(sys.argv[1]))
