"""Build the GRCh38 pan-biosample cCRE inventory from the SCREEN v4 BED.

See docs/human-work/elements.md for source attribution and column semantics.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
from pathlib import Path

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed
SOURCE_SHA256 = "a292aea64edea7efbef275140b78116efdef1bea5b729dc9e5513421dc868dda"
FIELDS = ("element", "assembly", "chrom", "start0", "end0", "anchor", "class")
CLASSES = ("PLS", "pELS", "dELS", "CA-H3K4me3", "CA-CTCF", "CA-TF", "CA", "TF")


def build(path):
    digest = hashlib.sha256()
    with path.open("rb") as raw:
        for chunk in iter(lambda: raw.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected the pinned SCREEN Registry-V4 GRCh38-cCREs.bed")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts = defaultdict(Counter)
    with (path.open(encoding="utf-8") as source,
          (OUTPUT / "elements.tsv.gz").open("wb") as raw,
          gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as gz,
          io.TextIOWrapper(gz, encoding="utf-8", newline="") as out):
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for line in source:
            chrom, start, end, anchor, element, kind = line.rstrip("\r\n").split("\t")
            if kind not in CLASSES or not 0 <= int(start) < int(end):
                raise ValueError(f"Unexpected class or interval on {element}")
            writer.writerow((element, "GRCh38", chrom, start, end, anchor, kind))
            counts[chrom][kind] += 1

    with (OUTPUT / "elements-index.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "elements", *CLASSES))
        for chrom, by_class in counts.items():
            writer.writerow((chrom, sum(by_class.values()), *(by_class[k] for k in CLASSES)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("bed", type=Path)
    build(cli.parse_args().bed)
