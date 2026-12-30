"""Project only frozen SF and SFq targets from the public GEO occupancy table.

Usage: python3 -B extract_primary.py SOURCE.txt.gz primary.csv
Use - for an uncompressed tab-separated stream on stdin.
"""
import csv
import gzip
from pathlib import Path
import sys

FIELDS = ("codon", "SF_rep1", "SF_rep2", "SFq_rep1", "SFq_rep2")
STOPS = {"UAA", "UAG", "UGA"}


def extract(source, dest):
    reader = csv.DictReader(source, delimiter="\t")
    if not reader.fieldnames or not set(FIELDS).issubset(reader.fieldnames):
        raise ValueError("Missing required source columns")
    rows = []
    for raw in reader:
        codon = raw["codon"].strip().upper().replace("T", "U")
        if len(codon) != 3 or set(codon) - set("ACGU") or codon in STOPS:
            continue
        rows.append({"codon": codon, **{k: raw[k].strip() for k in FIELDS[1:]}})
    if len(rows) != 61 or len({r["codon"] for r in rows}) != 61:
        raise ValueError("Expected 61 distinct sense codons")
    with Path(dest).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    source, dest = sys.argv[1:]
    if source == "-":
        extract(sys.stdin, dest)
    else:
        opener = gzip.open if source.endswith(".gz") else open
        with opener(source, "rt", encoding="utf-8", newline="") as f:
            extract(f, dest)
