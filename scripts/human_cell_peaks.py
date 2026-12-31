"""Index FANTOM5 peak evidence by the exact CL and UBERON terms recorded per library.

FANTOM5 © RIKEN licensed under CC Attribution 4.0 International.
See docs/human-work/cell-links.md for the interpretation and source terms.
"""
import csv
import gzip
import io
from collections import defaultdict
from pathlib import Path

from human_cage_counts import DATA, SHARDS


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def write_depths(root, libraries):
    with (root / "cell-peak-libraries.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("ontology_id", "n_libraries", "libraries"))
        for term in sorted(libraries):
            writer.writerow((term, len(libraries[term]), "|".join(sorted(libraries[term]))))


def build(root):
    libraries = defaultdict(set)
    for r in rows(root / "cage-samples.tsv"):
        if r["selected"] != "1":
            continue
        for term in r["ontology_ids"].split("|"):
            if term.startswith(("CL:", "UBERON:")):
                libraries[term].add(r["library_id"])
    write_depths(root, libraries)
    terms = sorted(libraries)

    # A single representative CAGE base can coincide with several genes.
    # Keep these IDs side by side without counting their tags more than once.
    genes = defaultdict(dict)
    for site in rows(root / "sites.tsv.gz"):
        for peak in filter(None, site["exact_peaks"].split(";")):
            genes[peak][site["gene_id"]] = site["symbol"]
    peaks = {r["tss_id"]: (r["chrom"], r["start_id"]) for r in rows(root / "promoters.tsv.gz")}
    output = root / "cell-peaks.tsv.gz"
    observed = matched = 0
    with output.open("wb") as raw, gzip.GzipFile(
        filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(["tss_id", "chrom", "start_id", "exact_ids", "exact_symbols", *terms])
        for shard in SHARDS:
            with gzip.open(root / f"cage-counts-{shard}.tsv.gz", "rb") as src:
                cols = {k: i for i, k in enumerate(next(src).decode().rstrip().split("\t"))}
                groups = [[cols[k] for k in libraries[term]] for term in terms]
                for line in src:
                    fields = line.rstrip().split(b"\t")
                    key = fields[0].decode()
                    chrom, start = peaks.pop(key)
                    ids = genes.get(key, {})
                    positive = [sum(fields[i] != b"0" for i in group) for group in groups]
                    if any(positive):
                        observed += 1
                        matched += bool(ids)
                    writer.writerow([key, chrom, start, "|".join(ids), "|".join(ids.values()), *positive])
    if peaks:
        raise ValueError("Not all FANTOM peaks have a raw count row")
    print(len(terms), "term columns,", observed, "peaks with a positive column,",
          matched, "of these match a gene start")


if __name__ == "__main__":
    build(DATA)
