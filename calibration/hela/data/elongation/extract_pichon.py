"""Digitize the green mean data in Pichon et al. Fig. 3F.

The source plot is rasterized. Adjacent symbols overlap, so these are detected
green marker peaks, not the original time-series values. Requires Poppler
pdfimages, Pillow, NumPy and SciPy.
"""
import argparse
import csv
import hashlib
import subprocess
import tempfile
from pathlib import Path

from PIL import Image
import numpy as np
from scipy.ndimage import center_of_mass, gaussian_filter, label, maximum_filter

HERE = Path(__file__).resolve().parent
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC5021097.1/PMC5021097.1.pdf"
SHA256 = "a14efc284976648efa76a1197e3939c7079bd32c5270e3c2aadbe2a887cad1a7"


def digitize(image):
    im = image.convert("RGB")
    if im.size != (1400, 1747):
        raise ValueError("Unexpected embedded Figure 3 image dimensions")
    # Tick-center coordinates in the native embedded figure, x = 0/400 s
    # and y = 1.0/0.4. The zero is the bleach time.
    x0, x400, y1, y04 = 1016.5, 1394.0, 1323.5, 1662.5
    a = np.asarray(im, dtype=float)
    green = np.maximum(0, np.minimum(a[:, :, 1] - a[:, :, 0],
                                     a[:, :, 1] - a[:, :, 2]) - 60)
    # Exclude the prebleach reference and all neighboring panels.
    left, top, right, bottom = 1028, 1320, 1373, 1666
    signal = gaussian_filter(green[top:bottom, left:right], 0.65)
    maxima = (signal == maximum_filter(signal, size=3)) & (signal > 65)
    labels, count = label(maxima)
    peaks = center_of_mass(signal, labels, range(1, count + 1))
    rows = []
    for y, x in sorted(peaks, key=lambda p: p[1]):
        y, x = y + top, x + left
        t = (x - x0) * 400 / (x400 - x0)
        intensity = 1 - (y - y1) * 0.6 / (y04 - y1)
        rows.append(dict(time_after_bleach_s_estimate=round(t, 1),
                         normalized_fluorescence_estimate=round(intensity, 3),
                         source="Fig3F_green_marker_peak"))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    if not args.pdf and not args.fetch:
        p.error("Supply --pdf or --fetch")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pdf = args.pdf or tmp / "article.pdf"
        if not args.pdf:
            subprocess.run(["curl", "-fsSL", "--max-time", "180", URL, "-o", str(pdf)], check=True)
        if hashlib.sha256(pdf.read_bytes()).hexdigest() != SHA256:
            raise ValueError("PDF differs from the digitized source")
        prefix = tmp / "figure"
        subprocess.run(["pdfimages", "-f", "4", "-l", "4", "-j", str(pdf), str(prefix)],
                       check=True, stderr=subprocess.DEVNULL)
        with Image.open(tmp / "figure-000.jpg") as image:
            rows = digitize(image)
        with (HERE / "pichon_fig3f.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
