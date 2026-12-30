"""Extract only the Fig. 1c mass axis, without reading histogram values.

Usage: python extract_coulter_axis.py 41467_2024_46056_MOESM4_ESM.xlsx
The source is the public Springer workbook linked in README.md.
"""
import csv
import hashlib
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SHA256 = "3c706a663a4f4fb460ec23ec60c049d8d558e11dca472c7cd13d53912d79539c"
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Workbook checksum differs from the cited source")
    with zipfile.ZipFile(path) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        labels = ["".join(e.itertext()) for e in strings.findall("x:si", NS)]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet2.xml"))
        for row in sheet.findall(".//x:row", NS):
            index = int(row.get("r"))
            if index < 3:
                continue
            # Restrict interpretation to column A. Other columns contain outcomes.
            cell = next(c for c in row.findall("x:c", NS) if c.get("r") == f"A{index}")
            value = cell.find("x:v", NS).text
            mass = float(labels[int(value)] if cell.get("t") == "s" else value)
            yield index, mass, mass / 1.06


if __name__ == "__main__":
    path = Path(sys.argv[1])
    out = Path(__file__).with_name("coulter_2024_axis.csv")
    with out.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("source_row", "wet_mass_ng_axis", "volume_pL_assuming_density_1p06"))
        writer.writerows(extract(path))
