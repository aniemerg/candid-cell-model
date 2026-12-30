"""Extract reserved Ginzberg HeLa Figure 2 endpoint observations after release.

Usage: python extract_ginzberg.py elife-26957-fig2-data1-v2.zip
The source figure script selects the third MATLAB cell array element.
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
import zipfile

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
SHA = "a858776cd0506072b893b065374e02e91584582eb5dd80246fa2c874721ade10"
MEMBER = "Figure 2-source code and data/DATA_HeLa_Exp3.mat"


def extract(path):
    blob = Path(path).read_bytes()
    if hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError("Ginzberg archive checksum mismatch")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        data = loadmat(io.BytesIO(z.read(MEMBER)))
    names = ("Ages", "Sizes", "Gem", "DNA", "NucArea")
    vectors = [np.asarray(data[name].ravel()[2], dtype=float).ravel()
               for name in names]
    if len({v.size for v in vectors}) != 1:
        raise ValueError("Source observation vectors have different lengths")
    fields = ("frame", "protein_au", "gem_au", "dna_au", "nuc_area_px")
    with (HERE / "hela_age.csv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=("source_index", "age_h", *fields),
                                        lineterminator="\n")
                writer.writeheader()
                for i, values in enumerate(zip(*vectors), start=1):
                    row = dict(zip(fields, (float(v) if np.isfinite(v) else "" for v in values)))
                    age = row["frame"]
                    writer.writerow(dict(source_index=i,
                                         age_h=age * 15 / 60 if age != "" else "", **row))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    extract(sys.argv[1])
