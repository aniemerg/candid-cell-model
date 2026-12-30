"""Extract only WT columns of Hochstoeger et al. Table S4.

Usage: python extract_hochstoeger.py sciadv.adi7830_tables_s1_s3_to_s6.zip
No spreadsheet library is required.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ARCHIVE_SHA = "c0b18db8f20be856b6d55a408d4fa8e2609331bbac06b2a9e0bfdd17810ed727"
TABLE_SHA = "8c5f3876508f6d95159fda9c0571373f57484ccdb6710b6161252305f88eeefd"
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def extract(archive):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError("Unexpected source archive")
    with ZipFile(archive) as z:
        table = z.read("adi7830_Table_S4.xlsx")
    if hashlib.sha256(table).hexdigest() != TABLE_SHA:
        raise ValueError("Unexpected source table")
    with ZipFile(io.BytesIO(table)) as z:
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            strings = ["".join(e.itertext()) for e in root.findall("x:si", NS)]
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in root.findall(".//x:row", NS):
            idx = int(row.get("r"))
            if idx == 1:
                continue
            cells = {c.get("r"): c for c in row.findall("x:c", NS)}
            def value(col):
                cell = cells.get(f"{col}{idx}")
                if cell is None:
                    return ""
                v = cell.find("x:v", NS)
                if v is not None:
                    return strings[int(v.text)] if cell.get("t") == "s" else v.text
                inline = cell.find("x:is", NS)
                return "".join(inline.itertext()) if inline is not None else ""
            yield dict(ensembl_id=value("A"), gene_symbol=value("B"), gene_type=value("C"),
                       wt_canon_half_h=value("L"), wt_top_half_h=value("M"),
                       wt_canon_r2=value("H"), wt_top_r2=value("I"))


if __name__ == "__main__":
    dest = Path(__file__).with_name("hochstoeger_wt_half_lives.csv.gz")
    with dest.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=("ensembl_id", "gene_symbol", "gene_type",
                "wt_canon_half_h", "wt_top_half_h", "wt_canon_r2", "wt_top_r2"))
            writer.writeheader()
            writer.writerows(extract(Path(sys.argv[1])))
