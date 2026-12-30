"""Read the HeLa S3 rows of Røst et al. Table S2 after pdftotext -layout.

Pass the text file extracted from the original supplementary PDF.
The published PDF rounds concentrations to three significant figures.
"""
import csv
import re
import sys
from pathlib import Path


def extract(path, header, field):
    lines = Path(path).read_text().splitlines()
    start = next(i for i, line in enumerate(lines)
                 if header in line and "HeLa S3" not in line)
    label = next(i for i in range(start, len(lines)) if "HeLa S3" in lines[i])
    out = []
    for line in lines[label-2:label+3]:
        cols = re.split(r"\s{2,}", line.strip())[-22:]
        out.append(float(cols[field].replace("‐", "-").replace("−", "-")) * 1000)
    return out


if __name__ == "__main__":
    path = sys.argv[1]
    # The first matching header lines identify the two horizontal panels.
    lactate = extract(path, "GL3P", -2)
    pyruvate = extract(path, "PRPP", 8)
    with Path(__file__).with_name("rost.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["replicate", "lactate_mM", "pyruvate_mM", "lactate_pyruvate_ratio"])
        for i, (lac, pyr) in enumerate(zip(lactate, pyruvate), 1):
            writer.writerow([i, f"{lac:.5g}", f"{pyr:.5g}", f"{lac/pyr:.6g}"])
