"""Extract the raw HeLa copy numbers from Supplementary Table S3.

Dolgalev, Safonov, Arzumanian, Kiseleva & Poverennaya, IJMS 2023, doi:10.3390/ijms24032081.
Usage, with openpyxl installed:
    python -m calibration.hela.tools.import_abundance ijms-24-02081-s001.zip
    ... --release    # separate, previously reserved study columns

Study totals on Table S1 include unassigned proteins. Table S3 contains
only assigned entries. Keep each accession and its source line. Never use
the all-study 'Normalized average' to train or select the transfer model.
"""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import openpyxl

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9916689.1/ijms-24-02081-s001.zip"
SHA256 = "c5c62703bd4147fccffb5df438eda463f4f6b3c14b0e65526f5eff78341cdee2"
DATA = Path(__file__).resolve().parents[1] / "data/abundance"
FIELDS = ("row", "accession", "gene", "aa", "mass_Da")
DEV = ("NA11", "WI12", "KU14", "HE15", "IT16")
HELD = ("BJ17", "MO21")


def extract(source: Path, release: bool, out: Path = DATA):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError(f"Source changed. Check archive provenance at {SOURCE}")
    with ZipFile(source) as archive:
        book = openpyxl.load_workbook(io.BytesIO(archive.read("Table S3.xlsx")),
                                      read_only=True, data_only=True)
    columns, first, last = (HELD, 10, 12) if release else (DEV, 5, 10)
    sheet = book["HeLa"].iter_rows(max_col=last, values_only=True)
    if next(sheet)[first:last] != columns:
        raise ValueError("Unexpected study order")
    out.mkdir(parents=True, exist_ok=True)
    path = out / ("reserved.csv.gz" if release else "development.csv.gz")
    with path.open("wb") as handle, gzip.GzipFile(fileobj=handle, mode="wb", filename="", mtime=0) as stream:
        with io.TextIOWrapper(stream, encoding="utf8", newline="") as text:
            writer = csv.writer(text, lineterminator="\n")
            writer.writerow((*FIELDS, *columns))
            n = 0
            for row, values in enumerate(sheet, 2):
                amounts = values[first:last]
                if all(value is None for value in amounts):
                    continue
                if any(value is not None and value < 0 for value in amounts):
                    raise ValueError(f"Negative copies at HeLa row {row}")
                writer.writerow((row, *values[1:5], *amounts))
                n += 1
    print(f"{path}: {n} accessions, {', '.join(columns)}")
    book.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--release", action="store_true")
    args = parser.parse_args()
    extract(args.source, args.release)
