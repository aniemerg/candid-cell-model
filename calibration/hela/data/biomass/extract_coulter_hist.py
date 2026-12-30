"""Extract explicitly selected Figure 1c normalized-count traces.

Usage: python extract_coulter_hist.py SOURCE.xlsx OUTPUT.csv.gz 1 2 3 4 5 6
Select repeat numbers explicitly to preserve the reserved columns.
"""
import csv
import gzip
import hashlib
import io
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SHA256 = "3c706a663a4f4fb460ec23ec60c049d8d558e11dca472c7cd13d53912d79539c"
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def extract(path, repeats):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Workbook checksum differs from the cited source")
    if not repeats or len(set(repeats)) != len(repeats) or any(i not in range(1, 9) for i in repeats):
        raise ValueError("Choose distinct repeat numbers from 1 to 8")
    with zipfile.ZipFile(path) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        labels = ["".join(e.itertext()) for e in strings.findall("x:si", NS)]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet2.xml"))
        for row in sheet.findall(".//x:row", NS):
            index = int(row.get("r"))
            if index < 3:
                continue
            cells = {c.get("r"): c for c in row.findall("x:c", NS)}
            def value(column):
                cell = cells[f"{column}{index}"]
                text = cell.find("x:v", NS).text
                return float(labels[int(text)] if cell.get("t") == "s" else text)
            mass = value("A")
            for repeat in repeats:
                yield index, repeat, mass, mass / 1.06, value(chr(ord("A") + repeat))


if __name__ == "__main__":
    source, output = map(Path, sys.argv[1:3])
    repeats = list(map(int, sys.argv[3:]))
    with output.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("source_row", "repeat", "wet_mass_ng_axis", "volume_pL_assuming_density_1p06", "normalized_counts"))
            writer.writerows(extract(source, repeats))
