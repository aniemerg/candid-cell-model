"""Extract Ginzberg Figure 1 experiments after forecast release.

Usage: python extract_ginzberg_fig1.py ARCHIVE.zip --experiments 1 2 3 4
The indices select the source MATLAB replicate cells. The script writes
only the explicitly selected experiments. Source index is local to each.
"""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import zipfile

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
SHA = "1b27cc929846f97c8b12393f6d0bdf1ddf0f8bb19936912ca3203bef1a5bdd1f"
MEMBER = "Figure 1-source code and data/Figure_1_DATA.mat"


def extract(path, experiments):
    if not experiments or len(set(experiments)) != len(experiments) or any(
            i not in (1, 2, 3, 4) for i in experiments):
        raise ValueError("Select distinct source experiment indices 1–4")
    blob = Path(path).read_bytes()
    if hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError("Ginzberg Figure 1 archive checksum mismatch")
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        data = loadmat(io.BytesIO(z.read(MEMBER)), variable_names=["Ages", "Sizes", "nlogGem", "interval"])
    interval = data["interval"].ravel()
    with (HERE / "hela_replicates.csv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                fields = ("experiment", "source_index", "frame_min", "frame", "age_h",
                          "protein_au", "nlog_gem")
                writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                for exp in experiments:
                    age, size, gem = (np.asarray(data[k].ravel()[exp - 1], dtype=float).ravel()
                                      for k in ("Ages", "Sizes", "nlogGem"))
                    if not len(age) == len(size) == len(gem):
                        raise ValueError("Figure 1 observation lengths differ")
                    dt = float(interval[exp - 1])
                    for j, (a, s, g) in enumerate(zip(age, size, gem), start=1):
                        finite = lambda x: float(x) if np.isfinite(x) else ""
                        writer.writerow(dict(experiment=exp, source_index=j, frame_min=dt,
                                             frame=finite(a), age_h=finite(a * dt / 60),
                                             protein_au=finite(s), nlog_gem=finite(g)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("--experiments", type=int, nargs="+", required=True)
    args = parser.parse_args()
    extract(args.archive, args.experiments)
