"""Extract only the designated HeLa rows from the Jin et al. article HTML.

Usage: python extract_tables.py /path/to/PMC7212654.html
Requires Beautiful Soup. No figure values or other cell lines are exported.
"""
import csv
import re
import sys
from pathlib import Path

from bs4 import BeautifulSoup

HERE = Path(__file__).resolve().parent
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)"


def extract(table, conditions, unit, destination):
    rows = table.select("tr")
    names = [c.get_text(" ", strip=True) for c in rows[0].select("th,td")]
    result = []
    for row in rows[1:]:
        cells = [c.get_text(" ", strip=True) for c in row.select("th,td")]
        if not cells or cells[0] not in conditions:
            continue
        if len(cells) != len(names):
            raise ValueError("Unexpected table shape")
        for name, value in zip(names[1:], cells[1:]):
            match = re.fullmatch(rf"({NUMBER})\s*±\s*({NUMBER})\s*(\**)", value)
            if not match:
                raise ValueError(f"Unexpected cell format for {name}")
            mean, sd, significance = match.groups()
            result.append(dict(condition=cells[0], analyte=name, mean=mean, sd=sd,
                               unit=unit, significance=significance))
    with (HERE / destination).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["condition", "analyte", "mean", "sd",
                                               "unit", "significance"])
        writer.writeheader()
        writer.writerows(result)


def main():
    soup = BeautifulSoup(Path(sys.argv[1]).read_text(), "html.parser")
    tables = [t for t in soup.select("table") if t.select("thead th")]
    extract(tables[0], {"HeLa-NC"}, "mM", "table1_hela_nc.csv")
    extract(tables[0], {"HeLa-siPGK1"}, "mM", "table1_hela_sipgk1.csv")
    extract(tables[1], {"HeLa-NC", "HeLa-siPGK1"},
            "nmol/min/mg_protein", "table2_hela.csv")


if __name__ == "__main__":
    main()
