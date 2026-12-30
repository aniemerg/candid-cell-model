"""Keep all late Sheet4-HeLa 15min observations separate from early inputs.

Calibrate on the three 30-min experiments after their initial comparison.
This experiment has no G1/S fluorescence, so only mass and division are
assessed. Use the same 30-min grid at ages 3–6 h to extract starting inputs.
"""
import argparse
from pathlib import Path

import openpyxl

from ..data.growth.extract import check, PNAS_SHA
from ..measures import DATA, write


def extract(path, phase):
    check(path, PNAS_SHA)
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = book["Sheet4-HeLa 15min"]
    rows = sheet.values
    names, experiments, _ = next(rows), next(rows), next(rows)
    cols = list(range(0, len(names), 3))
    starts = {}
    records = []
    for row in rows:
        for i in cols:
            t, value, label = row[i:i+3]
            if label == "Birth":
                starts[i] = t
            if i not in starts or not isinstance(t, (float, int)):
                continue
            age = t - starts[i]
            if phase == "early":
                if not (3 <= age <= 6 and age*2 == round(age*2)):
                    continue
                label = None
            elif age <= 6:
                continue
            if not isinstance(value, (float, int)) or value <= 0:
                value = None
            if value is not None or label:
                records.append(dict(cell_id=names[i], age_h=age, dry_mass_pg=value, event=label))
    book.close()
    records.sort(key=lambda r: (int(r["cell_id"].split("#")[-1]), r["age_h"]))
    write(DATA / "growth" / f"fast_{phase}.csv.gz", records)
    counts = {}
    for r in records:
        counts[r["cell_id"]] = counts.get(r["cell_id"], 0)+1
    print(f"{phase}: {len(counts)} cells out of {len(cols)}. {len(records)} records.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("phase", choices=("early", "late"))
    args = ap.parse_args()
    extract(args.source, args.phase)
