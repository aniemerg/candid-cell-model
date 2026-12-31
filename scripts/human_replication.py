"""Transpose GEO timing profiles and index published human initiation calls.

Python 3.11+. Sources, interpretation and reuse are in docs/human-work/replication.md.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import io
from pathlib import Path

OUTPUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"
BIN = 50_000
FRACTIONS = [f"S{i}" for i in range(1, 17)]


def sources(directory):
    with (OUTPUT / "replication-sources.tsv").open(encoding="utf-8") as manifest:
        for source in csv.DictReader(manifest, delimiter="\t"):
            path = directory / source["url"].rsplit("/", 1)[1]
            with path.open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != source["sha256"]:
                    raise ValueError(f"Unexpected source bytes for {path}")
            yield source["source"], path


def rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            # A trailing tab can mark a missing value for the final genomic bin.
            yield line.rstrip("\r\n").split("\t")


def export(name, columns, records):
    with (OUTPUT / f"replication-{name}.tsv.gz").open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(records)


def candidates(paths, h9):
    # Merge by the authors' HO identifiers. Overlap alone never merges records.
    calls = {}
    for category in ("core", "stochastic"):
        for chrom, left, right, key in rows(paths[category]):
            if key in calls:
                raise ValueError(f"Repeated pooled ID {key}")
            calls[key] = chrom, int(left), int(right), category
    groups = ("H9_SNS", "HC_SNS", "HMEC_SNS")
    membership = collections.defaultdict(set)
    for source in groups:
        for chrom, left, right, key in rows(paths[source]):
            if calls[key][:3] != (chrom, int(left), int(right)):
                raise ValueError(f"Conflicting coordinates for {key}")
            membership[key].add(source)
    for key in sorted(calls, key=lambda k: int(k.removeprefix("HO_"))):
        chrom, start, end, category = calls[key]
        contexts = membership.get(key, ())
        windows = []
        if "H9_SNS" in contexts:
            for i in range(start // BIN, (end - 1) // BIN + 1):
                if (chrom, i * BIN) in h9:
                    windows.append(h9[chrom, i * BIN])
        yield (key, "GRCh38", chrom, start, end, category,
               *("listed" if group in contexts else "" for group in groups), "|".join(windows))


def zones(path, by_bin):
    for row, (chrom, left, right) in enumerate(rows(path), 1):
        key = f"H1:{chrom}:{left}-{right}"
        positions = range(int(left), int(right), BIN)
        for start in positions:
            by_bin[chrom, start].append(key)
        yield key, "GRCh38", chrom, left, right, "H1", len(positions), row


def profiles(paths, by_bin, h9):
    for sample in ("H1", "H9", "HCT116"):
        # The first three source rows are chromosome, start and end. The next
        # sixteen are smoothed scores in S phase order. Preserve all raw strings.
        matrix = list(rows(paths[sample]))
        for chrom, left, right, *values in zip(*matrix, strict=True):
            start = int(left)
            key = f"{sample}:{chrom}:{left}"
            if sample == "H9":
                h9[chrom, start] = key
            ids = by_bin.get((chrom, start), ()) if sample == "H1" else ()
            peak = ""
            if not all(values):
                status = "partial" if any(values) else "missing"
            else:
                vector = list(map(float, values))
                maximum = max(vector)
                status = "complete" if maximum > 0 else "zero"
                if maximum > 0:
                    peak = "|".join(f for f, value in zip(FRACTIONS, vector, strict=True) if value == maximum)
            yield key, sample, "GRCh38", chrom, left, right, status, peak, "|".join(ids), *values


def build(directory):
    paths = dict(sources(directory))
    by_bin = collections.defaultdict(list)
    h9 = {}
    export("zones", "zone_id assembly chrom start0 end0 sample n_bins source_row",
           zones(paths["H1_zones"], by_bin))
    export("timing", "timing_id sample assembly chrom start0 end0 status peak_fraction zone_ids "
           + " ".join(FRACTIONS), profiles(paths, by_bin, h9))
    export("origins", "origin_id assembly chrom start0 end0 pooled_class H9_SNS HC_SNS HMEC_SNS "
           "h9_timing_ids", candidates(paths, h9))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
