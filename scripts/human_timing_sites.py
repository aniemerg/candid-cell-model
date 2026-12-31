#!/usr/bin/env python3
"""Link GENCODE 50 transcript starts to human GSE137764 replication timing bins.

Containment only: a start matches when it falls inside a bin [start0, end0).
No nearest-interval/nearest-gene lookup, no scores, no imputation.
"""
import csv
import gzip
import io
import sys
from pathlib import Path

# DIRECTORY holds replication-timing.tsv.gz (bins) + sites.tsv.gz (starts);
# output timing-sites.tsv.gz is written back into the same DIRECTORY.
BIN = 50_000
SAMPLES = ("H1", "H9", "HCT116")
HEADER = ["gene_id", "symbol", "start_id", *SAMPLES, *(s + "_status" for s in SAMPLES)]


def rows(path):
    """Yield rows of a GZIP TSV, rejecting files without a header."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"{path.name}: missing header")
        yield from reader


def load_bins(path):
    """Index (sample, chrom, start0 // BIN) -> {start0: (end0, timing_id, status)}."""
    table = {}
    for r in rows(path):
        if r["assembly"] != "GRCh38" or r["sample"] not in SAMPLES:
            raise ValueError(f"{path.name}: bad assembly/sample {r['sample']!r}")
        start0, end0 = int(r["start0"]), int(r["end0"])
        if start0 % BIN or not start0 < end0 <= start0 + BIN or not r["timing_id"].strip():
            raise ValueError(f"{path.name}: malformed bin {start0}-{end0}")
        slot = table.setdefault((r["sample"], r["chrom"], start0 // BIN), {})
        if start0 in slot:
            raise ValueError(f"{path.name}: duplicate bin key {r['chrom']}:{start0}")
        slot[start0] = (end0, r["timing_id"], r["status"])
    return table


def load_sites(path):
    """Keep one row per unique (locus, start), in first-seen order; timing may be absent."""
    seen = set()
    for r in rows(path):
        if not all(r[c].strip() for c in ("gene_id", "start_id", "chrom", "tss0")):
            raise ValueError(f"{path.name}: record missing required field")
        key = (r["gene_id"], r["start_id"])
        if key in seen:
            raise ValueError(f"Duplicate locus and start {key!r}")
        seen.add(key)
        yield r


def lookup(table, sample, chrom, tss0):
    """Return (timing_id, status) when a bin contains tss0, else ('', '')."""
    slot = table.get((sample, chrom, tss0 // BIN), {})
    for start0, (end0, timing_id, status) in slot.items():
        if start0 <= tss0 < end0:
            return timing_id, status
    return "", ""


def main(argv):
    if len(argv) != 2:
        print("usage: human_timing_sites.py DIRECTORY", file=sys.stderr)
        return 2
    home = Path(argv[1])
    bins = load_bins(home / "replication-timing.tsv.gz")
    sites = load_sites(home / "sites.tsv.gz")
    counts, unmatched = {s: 0 for s in SAMPLES}, 0
    with open(home / "timing-sites.tsv.gz", "wb") as raw, io.TextIOWrapper(
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0),
            encoding="utf-8", newline="") as h:
        writer = csv.writer(h, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for r in sites:
            cells = []
            for s in SAMPLES:
                timing_id, status = lookup(bins, s, r["chrom"], int(r["tss0"]))
                cells += [timing_id, status]
                counts[s] += bool(timing_id)
            unmatched += not any(cells[::2])
            writer.writerow([r["gene_id"], r["symbol"], r["start_id"], *cells[::2], *cells[1::2]])
    print("\n".join([f"{s}\t{counts[s]}" for s in SAMPLES] + [f"unmatched\t{unmatched}"]),
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
