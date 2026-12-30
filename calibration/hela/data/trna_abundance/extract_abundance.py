"""Extract source-specific HeLa tRNA proxies. Requires openpyxl.

Usage: python3 -B extract_abundance.py --array FILE.xlsx --seq FILE.csv.gz --out DIRECTORY
Inputs and interpretation are documented in README.md.
"""
import argparse
import csv
import gzip
from pathlib import Path

import openpyxl


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--array", type=Path, required=True)
    parser.add_argument("--seq", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    workbook = openpyxl.load_workbook(args.array, data_only=True, read_only=True)
    sheet = workbook["Fig. 4C"]
    panel = []
    for row in range(5, 46):
        cells = list(sheet.iter_rows(min_row=row, max_row=row, values_only=True))[0]
        panel.append({
            "source_probe": cells[0],
            "source_mean_val_reference_ratio": cells[21],
            "source_sd_val_reference_ratio": cells[22],
        })
    total = sum(row["source_mean_val_reference_ratio"] for row in panel)
    for row in panel:
        row["panel_normalized_fraction"] = row["source_mean_val_reference_ratio"] / total
    write_csv(args.out / "kirchner_panel.csv", list(panel[0]), panel)

    targets = {"AAT/C (Asn)": ("Asn", "GUU"), "GAT/C (Asp)": ("Asp", "GUC"),
               "CAT/C (His)": ("His", "GUG"), "TAT/C (Tyr)": ("Tyr", "GUA")}
    scenarios = []
    for row in panel:
        label = row["source_probe"]
        if label not in targets:
            continue
        amino_acid, anticodon = targets[label]
        fraction = row["panel_normalized_fraction"]
        count = fraction * 30_000_000
        scenarios.append({
            "amino_acid": amino_acid, "rna_anticodon_5to3": anticodon,
            "panel_normalized_fraction": fraction,
            "assumed_total_trna_molecules_per_cell": 30_000_000,
            "estimated_molecules_per_cell": count,
            "assumed_effective_volume_pL": 0.94,
            "estimated_effective_uM": count / (6.02214076e23 * 0.94e-12) * 1e6,
        })
    write_csv(args.out / "array_four_pool_scenario.csv", list(scenarios[0]), scenarios)

    with gzip.open(args.seq, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        next(reader)
        records = [(row[0], [float(x) for x in row[1:4]]) for row in reader
                   if "-" in row[0] and not row[0].startswith(("iMet-", "SeC-"))]
    totals = [sum(values[i] for _, values in records) for i in range(3)]
    seqrows = []
    for label, values in records:
        fractions = [values[i] / totals[i] for i in range(3)]
        seqrows.append({
            "source_anticodon_dna": label,
            **{f"source_rpm_hela_{i+1}": values[i] for i in range(3)},
            **{f"fraction_hela_{i+1}": fractions[i] for i in range(3)},
            "mean_fraction": sum(fractions) / 3,
        })
    write_csv(args.out / "forrest_hela_anticodons.csv", list(seqrows[0]), seqrows)


if __name__ == "__main__":
    main()
