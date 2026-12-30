"""Extract source-matched HeLa values from Seedhom et al. eLife 89015.

Usage: python3 -B extract_translation.py --source-dir DIR --out DIR
Requires openpyxl. Source URLs and interpretation are in README.md.
"""
import argparse
import csv
from pathlib import Path

import openpyxl


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    book = openpyxl.load_workbook(args.source_dir / "elife-89015-fig6-data1.xlsx",
                                  read_only=True, data_only=True)
    sheet = book["Figure 6 source data"]
    paired = []
    for n in range(86, 89):
        cells = next(sheet.iter_rows(min_row=n, max_row=n, values_only=True))
        mass, small, large = float(cells[5]), float(cells[6]), float(cells[7])
        capacity = large * 6
        paired.append({
            "source_row": n, "protein_pg_per_cell": mass,
            "rRNA_18S_copies_per_cell": small, "rRNA_28S_copies_per_cell": large,
            "assumed_elongation_aa_per_s": 6,
            "full_engagement_capacity_residues_per_cell_s": capacity,
            "full_engagement_capacity_pg_per_cell_h": capacity * 3600 * 110 / 6.02214076e23 * 1e12,
        })
    write_csv(args.out / "hela_paired_mass_ribosomes.csv", paired)

    book2 = openpyxl.load_workbook(args.source_dir / "elife-89015-fig2-data1.xlsx",
                                   read_only=True, data_only=True)
    sheet2 = book2["Figure 2B source data"]
    runoff = []
    for cells in sheet2.iter_rows(min_row=4, values_only=True):
        if cells[0] is not None:
            runoff.append({"time_s": float(cells[0]),
                           "HAR_signal": cells[1], "HAR_EME_signal": cells[2]})
    write_csv(args.out / "hela_runoff_representative.csv", runoff)


if __name__ == "__main__":
    main()
