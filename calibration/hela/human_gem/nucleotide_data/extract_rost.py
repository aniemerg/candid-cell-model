"""Rebuild the HeLa S3 nucleotide subset from Røst et al. Table S2."""

import argparse
import csv
import hashlib
import re
import subprocess
from decimal import Decimal
from pathlib import Path


PDF_SHA256 = "171959f18803f0e64329fe8fc1d4f0eb7371bda47814caec16fb53cb43a1a2d9"
ANALYTES = ("CTP", "UTP", "GTP", "dATP", "dCTP", "dGTP", "dTTP")
REPLICATES = tuple(range(1, 6))


def extract(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("Expected the original Røst et al. Table S2 PDF")
    content = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"], encoding="utf-8")
    values = {i: {} for i in REPLICATES}
    for page in content.split("\f"):
        if not page.strip():
            continue
        lines = page.splitlines()
        header = next(line for line in lines if line.lstrip().startswith("cell line"))
        metabolites = header.split()[3:]
        if "UTP" in metabolites:
            # The UDP-GlcNAc header wraps above and below the main label line.
            metabolites.insert(metabolites.index("UDP‐glu"), "UDP-GlcNAc")
        center = next(i for i, line in enumerate(lines) if "HeLa S3" in line)
        for i, line in zip(REPLICATES, lines[center - 2:center + 3], strict=True):
            # The center line carries the group label in columns before the replica.
            replica, *numbers = re.split(r"\s{2,}", line.strip())[-23:]
            if int(replica) != i:
                raise ValueError(f"Expected replicate {i}, found {replica}")
            for name, value in zip(metabolites, numbers, strict=True):
                if name in ANALYTES:
                    molar = Decimal(value.replace("‐", "-").replace("−", "-"))
                    values[i][name] = f"{molar * Decimal('1e6'):f}"
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, help="original Table S2 PDF from the supplementary archive")
    args = parser.parse_args()
    values = extract(args.pdf)
    rows = [[i, *(values[i][name] for name in ANALYTES)] for i in REPLICATES]
    output = Path(__file__).with_name("rost2020_hela_s3_nucleotide_pools.csv")
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["replicate", *(f"{name}_uM" for name in ANALYTES)])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
