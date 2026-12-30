"""Extract the one allowed input for each experiment-3 cell, without any late outcomes."""
from pathlib import Path
import argparse

import openpyxl

from ..data.growth.extract import check, PNAS_SHA
from ..measures import DATA, write
from runs.hela.growth import ANCHOR_H


def extract(path):
    check(path, PNAS_SHA)
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = book.worksheets[0].values
    names, experiments, _ = next(rows), next(rows), next(rows)
    chosen = [i for i in range(0, len(names), 3) if experiments[i] == "Expt #3"]
    born, mass = {}, {}
    for row in rows:
        for i in chosen:
            if i in mass:
                continue
            time, value, event = row[i:i+3]
            if event == "Birth":
                born[i] = time
            if (i in born and time == born[i] + ANCHOR_H
                    and isinstance(value, (int, float)) and value > 0):
                mass[i] = value
        if len(mass) == len(chosen):
            break
    book.close()
    write(DATA / "growth/anchors.csv", (
        dict(experiment="Expt #3", cell_id=names[i], age_h=ANCHOR_H, mass_pg=mass.get(i))
        for i in chosen))
    print(len(mass), "initial measurements for", len(chosen), "cells")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    extract(ap.parse_args().source)
