"""GENCODE 50 all-gene index: python3 human_gene_index.py DIRECTORY.

Reads gzipped inventory TSVs from DIRECTORY and writes genes-work.tsv.gz with
one row per exact gene_id in original genes.tsv.gz order. Rows remain source
inventory observations; no synthesis, prediction or alias assignment.
"""
import csv
import gzip
import io
import sys
from collections import defaultdict
from pathlib import Path

COLS = ["gene_id", "symbol", "gene_type", "hgnc_id", "chrom", "strand", "n_transcripts",
        "n_starts", "n_touch_screen", "n_touch_peak", "n_touch_exact",
        "n_touch_screen_exact", "junctions", "junction_shard", "splice_choices",
        "target_pairs", "regulator_pairs", "ambiguous_target_pairs",
        "ambiguous_regulator_pairs", "n_reported", "n_reported_zero",
        "reviewed_accessions", "ambiguous_accessions"]


def rows(directory, name):
    with gzip.open(directory / (name + ".tsv.gz"), "rt", encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def build(directory):
    out = {}
    for gene in rows(directory, "genes"):
        gid = gene["gene_id"]
        if not gid or gid in out:
            raise ValueError(f"Bad or duplicate gene ID {gid!r}")
        out[gid] = {col: gene[col] for col in COLS[:8]}
        out[gid].update({col: 0 for col in COLS[15:19]})
    for row in rows(directory, "sites-genes"):
        item = out[row["gene_id"]]
        if "n_touch_screen" in item:
            raise ValueError(f"Duplicate site summary for {row['gene_id']}")
        item.update({col: row[col] for col in COLS[8:12]})
    for row in rows(directory, "junctions"):
        item = out[row["gene_id"]]
        if "junctions" in item:
            raise ValueError(f"Duplicate junction summary for {row['gene_id']}")
        choices = sum(int(row[k]) for k in ("first", "last", "internal", "spanning"))
        item.update(junctions=row["junctions"], junction_shard=row["shard"], splice_choices=choices)

    # Count each endpoint independently, even for an autoregulatory
    # pair. A unique target can have an unresolved regulator and vice versa.
    for row in rows(directory, "pairs"):
        for role in ("regulator", "target"):
            ids = set(row[role + "_gene_ids"].split(";")) - {""}
            column = ("" if len(ids) == 1 else "ambiguous_") + role + "_pairs"
            for gid in ids:
                out[gid][column] += 1
    for row in rows(directory, "expression"):
        if row["gene_id"]:
            item = out[row["gene_id"]]
            if "n_reported" in item:
                raise ValueError(f"Duplicate expression summary for {row['gene_id']}")
            item.update(n_reported=row["n_reported"], n_reported_zero=row["n_reported_zero"])

    proteins = defaultdict(set)
    for row in rows(directory, "proteins"):
        ids = set(row["genes_by_hgnc"].split("|")) - {""}
        column = "reviewed_accessions" if len(ids) == 1 else "ambiguous_accessions"
        for gid in ids:
            proteins[gid, column].add(row["accession"])
    for gid, item in out.items():
        for col in ("reviewed_accessions", "ambiguous_accessions"):
            item[col] = "|".join(sorted(proteins.get((gid, col), ())))
    with open(directory / "genes-work.tsv.gz", "wb") as fh, gzip.GzipFile(
        fileobj=fh, mode="wb", filename="", mtime=0
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as tw:
        writer = csv.DictWriter(tw, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out.values())
    print(len(out), "loci")
    for col in ("n_reported", "reviewed_accessions", "ambiguous_accessions",
                "target_pairs", "regulator_pairs", "splice_choices"):
        print(col, sum(bool(row.get(col)) for row in out.values()))


if __name__ == "__main__":
    build(Path(sys.argv[1]))
