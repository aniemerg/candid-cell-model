"""Digitize green mean data in Pichon et al. Figs. 3D, 3F and 5D.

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


def digitize(image, series):
    im = image.convert("RGB")
    if series == "3f":
        size = (1400, 1747)
        x0, xend, tend, yhi, ylow, hi, low = 1016.5, 1394.0, 400, 1323.5, 1662.5, 1, 0.4
        left, top, right, bottom = 1028, 1320, 1373, 1666
    elif series == "5d":
        size = (1400, 1822)
        x0, xend, tend, yhi, ylow, hi, low = 98.5, 398.5, 300, 1134.5, 1384.5, 1, 0.6
        left, top, right, bottom = 111, 1128, 398, 1380
    elif series == "3d":
        size = (1400, 1747)
        x0, xend, tend, yhi, ylow, hi, low = 407.5, 45.5, -500, 1325.5, 1663.5, 1.5, 0
        left, top, right, bottom = 49, 1318, 410, 1666
    else:
        raise ValueError(series)
    if im.size != size:
        raise ValueError("Unexpected embedded figure dimensions")
    a = np.asarray(im, dtype=float)
    green = np.maximum(0, np.minimum(a[:, :, 1] - a[:, :, 0],
                                     a[:, :, 1] - a[:, :, 2]) - 60)
    # Exclude the prebleach reference and all neighboring panels.
    signal = gaussian_filter(green[top:bottom, left:right], 0.65)
    maxima = (signal == maximum_filter(signal, size=3)) & (signal > 65)
    labels, count = label(maxima)
    peaks = center_of_mass(signal, labels, range(1, count + 1))
    rows = []
    for y, x in sorted(peaks, key=lambda p: p[1]):
        y, x = y + top, x + left
        t = (x - x0) * tend / (xend - x0)
        intensity = hi - (y - yhi) * (hi - low) / (ylow - yhi)
        time_key = ("time_before_last_detection_s_estimate" if series == "3d"
                    else "time_after_bleach_s_estimate")
        rows.append({time_key: round(t, 1),
                     "normalized_fluorescence_estimate": round(intensity, 3),
                     "source": f"Fig{series.upper()}_green_marker_peak"})
    return rows


def write_series(series, rows):
    with (HERE / f"pichon_fig{series}.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    # Distinct peaks can share a rounded time coordinate. Average their
    # intensities for a single-valued comparison series.
    grouped = {}
    time_key = next(iter(rows[0]))
    for r in rows:
        grouped.setdefault(r[time_key], []).append(
            r["normalized_fluorescence_estimate"])
    with (HERE / f"pichon_fig{series}_mean_by_time.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([time_key, "normalized_fluorescence_estimate", "marker_count"])
        for t, values in sorted(grouped.items()):
            w.writerow([t, round(sum(values) / len(values), 3), len(values)])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--series", choices=("3d", "3f", "5d", "all"), default="all")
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
        for series, page in (("3d", 4), ("3f", 4), ("5d", 6)):
            if args.series not in ("all", series):
                continue
            prefix = tmp / f"figure{series}"
            subprocess.run(["pdfimages", "-f", str(page), "-l", str(page), "-j",
                            str(pdf), str(prefix)], check=True, stderr=subprocess.DEVNULL)
            with Image.open(tmp / f"figure{series}-000.jpg") as image:
                rows = digitize(image, series)
            write_series(series, rows)


if __name__ == "__main__":
    main()
