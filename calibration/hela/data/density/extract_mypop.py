"""Extract only the prespecified Fig. 6b untreated HeLa columns after release.

Usage: python extract_mypop.py --release /path/to/42003_2026_10272_MOESM4_ESM.xlsx
No measurements are read unless this command is explicitly invoked.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def extract(path):
    with ZipFile(path) as archive:
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        names = [x.get("name") for x in workbook.iter() if x.tag.endswith("}sheet")]
        sheet = ET.fromstring(archive.read(
            "xl/worksheets/sheet" + str(names.index("Fig. 6") + 1) + ".xml"))
        cells = {c.get("r"): c for c in sheet.findall(".//m:c", NS)}
        def number(address):
            c = cells.get(address)
            if c is None or c.get("t", "n") != "n":
                return None
            value = c.findtext("m:v", None, NS)
            return float(value) if value is not None else None

        rows = []
        for address in sorted(cells, key=lambda s: (int(re.search(r"\d+", s)[0]), s)):
            match = re.fullmatch(r"A(\d+)", address)
            if not match or int(match[1]) < 5:
                continue
            row = int(match[1])
            time = number(address)
            if time is None:
                continue
            for column in ("B", "C", "D", "E"):
                count = number(column + str(row))
                rows.append(dict(time_h=time, source_column=column,
                                 object_count_percent=count if count is not None else ""))
    if not rows:
        raise ValueError("No Fig. 6b untreated time rows found")
    with gzip.open(HERE / "hela_untreated.csv.gz", "wt", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (HERE / "release.json").write_text(json.dumps(dict(
        workbook_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        source="doi:10.1038/s42003-026-10272-2, Supplementary Data 2, Fig. 6",
        selection="Fig. 6b, columns A (hours) and B:E (untreated HeLa)",
        columns_are="Unidentified replicate columns; independence not established",
        rows=len(rows)), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--release", required=True, type=Path)
    extract(parser.parse_args().release)
