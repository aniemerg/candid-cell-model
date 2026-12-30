"""Extract the two HeLa rows from Choe et al. Data S1 without Excel dependencies.

Pass the original 1-s2.0-S0006349525002115-mmc2.xlsx as the argument.
The worksheet contains concentrations in M. Output is in mM.
"""
import csv
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def extract(path):
    with zipfile.ZipFile(path) as book:
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            strings = ["".join(t.text or "" for t in si.findall(".//s:t", NS))
                       for si in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("s:si", NS)]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet3.xml"))
        for row in sheet.findall(".//s:sheetData/s:row", NS):
            cells = {}
            for cell in row.findall("s:c", NS):
                key = "".join(x for x in cell.get("r", "") if x.isalpha())
                val = cell.find("s:v", NS)
                value = val.text if val is not None else ""
                if cell.get("t") == "s":
                    value = strings[int(value)]
                if cell.get("t") == "inlineStr":
                    value = "".join(t.text or "" for t in cell.findall(".//s:t", NS))
                cells[key] = value
            if cells.get("A") == "This study" and cells.get("B") in ("HeLa", "Hela_Oligomycin"):
                yield cells["B"], float(cells["Q"]) * 1000, float(cells["P"]) * 1000


if __name__ == "__main__":
    output = Path(__file__).with_name("choe.csv")
    with output.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["source_cell_label", "lactate_mM", "pyruvate_mM", "lactate_pyruvate_ratio"])
        for label, lactate, pyruvate in extract(sys.argv[1]):
            writer.writerow([label, f"{lactate:.7g}", f"{pyruvate:.7g}", f"{lactate / pyruvate:.6g}"])
