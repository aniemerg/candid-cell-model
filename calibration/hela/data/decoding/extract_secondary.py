"""Project separately released rescue and serum comparisons from GEO.

Usage: python3 -B extract_secondary.py SOURCE.txt.gz rescue.csv serum.csv
Use - for an uncompressed tab-separated stream on stdin.
"""
import csv
import gzip
from pathlib import Path
import sys

RESCUE = ("codon", "SFqR_rep1", "SFqR_rep2")
SERUM = ("codon", "S_rep1", "S_rep2", "Sq_rep1", "Sq_rep2")
STOPS = {"UAA", "UAG", "UGA"}


def extract(source, rescue_dest, serum_dest):
    reader = csv.DictReader(source, delimiter="\t")
    if not reader.fieldnames or not set(RESCUE + SERUM).issubset(reader.fieldnames):
        raise ValueError("Missing required source columns")
    rows = []
    for raw in reader:
        codon = raw["codon"].strip().upper().replace("T", "U")
        if len(codon) != 3 or set(codon) - set("ACGU") or codon in STOPS:
            continue
        rows.append({k: codon if k == "codon" else raw[k].strip()
                     for k in set(RESCUE + SERUM)})
    if len(rows) != 61 or len({r["codon"] for r in rows}) != 61:
        raise ValueError("Expected 61 distinct sense codons")
    for dest, fields in ((rescue_dest, RESCUE), (serum_dest, SERUM)):
        with Path(dest).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    source, rescue_dest, serum_dest = sys.argv[1:]
    if source == "-":
        extract(sys.stdin, rescue_dest, serum_dest)
    else:
        opener = gzip.open if source.endswith(".gz") else open
        with opener(source, "rt", encoding="utf-8", newline="") as f:
            extract(f, rescue_dest, serum_dest)
