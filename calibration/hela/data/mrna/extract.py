"""Extract normal HeLa expression and WT RNA turnover/footprints from public tables.

Usage: python extract.py nag-s5.xls hgnc.txt gse.tar.gz kgXrefOld6.txt.gz
Requires xlrd. See README.md for pinned source URLs and interpretation.
"""
import csv
import gzip
import hashlib
import io
import math
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import xlrd

HERE = Path(__file__).resolve().parent
SHA = (
    "914651468d0c1fbdf79bccb83853ba776b7d7093ddf44a3314409be16108c5bc",
    "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165",
    "2d4f3c5db0997b7282bba4486ed63c77fd04fcec0c77981b01fbd005154e5926",
    "17a6c8c7796db34d07da9d46dbd82bdef7b2c9bcbf5207e8bef2020ddc5da861",
)


def write(name, fields, rows):
    with (HERE / name).open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


def hgnc(path):
    ids, approved, aliases = defaultdict(set), set(), defaultdict(set)
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"]
            approved.add(symbol)
            for gene in row["ensembl_gene_id"].split("|"):
                if gene:
                    ids[gene].add(symbol)
            for field in ("prev_symbol", "alias_symbol"):
                for alias in row[field].split("|"):
                    if alias:
                        aliases[alias].add(symbol)

    def resolve(symbol):
        if symbol in approved:
            return symbol
        matches = aliases.get(symbol, set())
        return next(iter(matches)) if len(matches) == 1 else ""

    return ids, resolve


def expression(path, ids):
    sheet = xlrd.open_workbook(path).sheet_by_index(0)
    data = []
    for index in range(1, sheet.nrows):
        row = sheet.row_values(index)
        fpkm = row[8]
        if not isinstance(fpkm, (float, int)) or not math.isfinite(fpkm) or fpkm < 0:
            continue
        ensembl = str(row[0]).split(";")
        matches = ids.get(ensembl[0], set()) if len(ensembl) == 1 else set()
        symbol = next(iter(matches)) if len(matches) == 1 else ""
        status = "unique_hgnc" if symbol else ("grouped_ensembl" if len(ensembl) > 1 else "unmapped_or_ambiguous")
        data.append(dict(source_ensembl_ids=row[0], source_gene_names=row[1],
                         gene_symbol=symbol, mapping_status=status, fpkm=fpkm,
                         fpkm_ci_low=row[9], fpkm_ci_high=row[10]))
    total = sum(row["fpkm"] for row in data)
    for row in data:
        fraction = row["fpkm"] / total
        row.update(fraction_of_source_fpkm=fraction, copies_at_300k=300000*fraction,
                   copies_at_580k=580000*fraction)
    write("nagaraj_expression.csv.gz", list(data[0]), data)


def stability_and_footprints(path, xref_path, resolve):
    with gzip.open(xref_path, "rt", encoding="utf-8") as f:
        xref = {a[0]: a[4] for line in f for a in [line.rstrip("\n").split("\t")]}
    with tarfile.open(path, "r:gz") as archive:
        with io.TextIOWrapper(archive.extractfile("GSE102113_BRIC_half_lives.csv")) as f:
            half = []
            for row in csv.DictReader(f):
                t = float(row["WT_half_life_hrs"]) if row["WT_half_life_hrs"] else None
                half.append(dict(source_gene=row["gene_name"], gene_symbol=resolve(row["gene_name"]),
                                 wt_half_life_h=t, reported_at_24h_cap=int(t == 24),
                                 regression_r2=row["R-square_from_regression"]))
        write("arango_wt_half_lives.csv.gz", list(half[0]), half)
        with io.TextIOWrapper(archive.extractfile("GSE102113_RiboSeq_processed_data.csv")) as f:
            footprint = []
            for row in csv.DictReader(f):
                if row["condition"] != "WT":
                    continue
                transcript = row["gene"]
                source_symbol = xref.get(transcript, "")
                rna = float(row["RNA_FPM"])
                cds = float(row["RPF_CDS_FPM"])
                footprint.append(dict(ucsc_transcript=transcript, source_symbol=source_symbol,
                                      gene_symbol=resolve(source_symbol), replicate=row["replicate"],
                                      cds_nt=row["CDS_len"], rna_fpm=rna, rpf_cds_fpm=cds,
                                      rpf_cds_to_rna_fpm=cds/rna if rna > 0 else None))
        write("arango_wt_footprints.csv.gz", list(footprint[0]), footprint)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    paths = sys.argv[1:]
    for path, expected in zip(paths, SHA):
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
            raise ValueError("Source checksum mismatch: " + path)
    ids, resolve = hgnc(paths[1])
    expression(paths[0], ids)
    stability_and_footprints(paths[2], paths[3], resolve)
