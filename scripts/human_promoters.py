"""Build the human FANTOM5 hg38_v7 CAGE peak inventory with Python 3.11+.

FANTOM5 © RIKEN licensed under CC Attribution 4.0 International.
See docs/human-work/promoters.md for sources, coordinate conventions and reuse.
"""

import argparse
import csv
import gzip
import hashlib
import io
from contextlib import contextmanager
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"
COORDINATES = (
    "tss_id", "source_peak", "mapping", "assembly", "chrom", "strand",
    "start0", "end0", "rep_start0", "rep_end0",
)
ANNOTATION = (
    "tss_name", "transcripts", "distance_bp", "gene_sources", "symbols",
    "hgnc_ids", "entrez_ids", "uniprot_ids",
)


def sources(directory):
    with (OUTPUT / "promoters-sources.tsv").open(encoding="utf-8") as manifest:
        for item in csv.DictReader(manifest, delimiter="\t"):
            path = directory / item["url"].rsplit("/", 1)[1]
            with path.open("rb") as raw:
                if hashlib.file_digest(raw, "sha256").hexdigest() != item["sha256"]:
                    raise ValueError(f"Unexpected FANTOM5 source content in {path}")
            yield item["role"], path


def rows(path):
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


@contextmanager
def table(stem, header):
    with (OUTPUT / f"{stem}.tsv.gz").open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        yield writer


def counts(path):
    # Aggregate across the complete matrix, including replicate columns.
    data = rows(path)
    _, *samples = next(data)
    stats, *_ = next(data)
    if stats != "01STAT:MAPPED" or len(samples) != 1829:
        raise ValueError("Expected the human phase 1+2 peak count matrix")
    for key, *values in data:
        if len(values) != len(samples):
            raise ValueError(f"Missing counts for {key}")
        yield key, (len(values) - values.count("0"), sum(map(int, values)))


def annotations(paths):
    # Each file uses the complete source ID as key. The BED order differs.
    names = {key: name for key, name, old in rows(paths["names"])}
    for key, tx, distance, entrez, hgnc, proteins, _, symbols, _, genes in rows(paths["genes"]):
        yield key, (names.pop(key), tx, distance, genes, symbols, hgnc, entrez, proteins)


def coordinates(bed, mapping):
    chrom, left, right, key, _, strand, start, end, _ = bed
    source_peak, _, tss = key.partition(";")
    assembly = "GRCh37" if mapping == "dropped" else "GRCh38"
    return tss, source_peak, mapping, assembly, chrom, strand, left, right, start, end


def build(directory):
    paths = dict(sources(directory))
    totals = dict(counts(paths["counts"]))
    info = dict(annotations(paths))
    with (table("promoters", (*COORDINATES, "start_id", *ANNOTATION, "positive_samples", "tags")) as main,
          table("promoters-genes", ("tss_id", "gene_source", "n_sources")) as genes,
          table("promoters-excluded", (*COORDINATES, *ANNOTATION)) as excluded):
        for bed in rows(paths["recommended"]):
            key = bed[3]
            mapping = {"hg19": "fair", "hg38": "new"}[key.split("::", 1)[0]]
            position = coordinates(bed, mapping)
            # BED thick intervals occasionally span two or three bases.
            chrom, strand, _, _, start, end = position[4:]
            start_id = f"hg38:{chrom}:{strand}:{start}" if int(end) == int(start) + 1 else ""
            annotation = info.pop(key)
            main.writerow((*position, start_id, *annotation, *totals.pop(key)))
            # Keep the explicit Gene_source list independent of all other lists.
            identifiers = annotation[3].split()
            for identifier in identifiers:
                genes.writerow((position[0], identifier, len(identifiers)))
        for bed in rows(paths["problematic"]):
            excluded.writerow((*coordinates(bed, "problematic"), *info.pop(bed[3])))
        for bed in rows(paths["dropped"]):
            excluded.writerow((*coordinates(bed, "dropped"), *([""] * len(ANNOTATION))))
    if info or totals:
        raise ValueError("Unmatched annotations or count rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
