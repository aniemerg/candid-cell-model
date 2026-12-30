"""Approximate band-intensity ratios from the WT blot in Burtnyak SI Fig S9A.

Usage: python3 extract_s9_apb.py /path/to/supplement.pdf OUTPUT_DIR
This is exploratory image densitometry, not an author-reported percentage.
Requires Pillow and Poppler. The source is a small, processed raster with
possible saturation. The range below is a sensitivity to integration windows
and background, not biological uncertainty or a confidence interval.
"""
import argparse
import csv
from pathlib import Path
import tempfile

from PIL import ImageDraw

from extract_s9 import read_image

DOSES = [0, 1, 5, 10, 25, 50, 75, 100, 250]
LANES = [(409, 14), (452, 14), (487, 13), (522, 13), (555, 13),
         (588, 13), (620, 13), (669, 17), (712, 17)]
# Hand-located centers in the embedded figure, allowing for lane curvature.
BANDS = {
    "Asn": {
        "Q": [196, 195, 196, 193, 188, 188, 185, 202, 207],
        "G": [229, 226, 227, 226, 228, 228, 228, 228, 228],
        "background_rows": [(174, 179), (239, 244)],
    },
    "His": {
        "Q": [280, 280, 283, 282, 281, 282, 285, 289, 287],
        "G": [310, 307, 307, 305, 308, 310, 311, 311, 310],
        "background_rows": [(260, 265), (323, 327)],
    },
}


def integrated(gray, x, width, y, half, rows, offset):
    def background(bounds):
        return sum(gray.getpixel((i, j))
                   for i in range(x-width, x+width+1)
                   for j in range(*bounds)) / ((2*width+1)*(bounds[1]-bounds[0]))

    lo, hi = rows
    b0, b1 = background(lo), background(hi)
    y0, y1 = sum(lo)/2, sum(hi)/2
    return sum(b0 + (b1-b0)*(j-y0)/(y1-y0) + offset - gray.getpixel((i, j))
               for i in range(x-width, x+width+1)
               for j in range(y-half, y+half+1))


def ratio(q, g):
    # Negative background-subtracted signal is clipped only for this estimator.
    q, g = max(0, q), max(0, g)
    return q/(q+g) if q+g else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("pdf", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        image = read_image(args.pdf, tmp)
    gray = image.convert("L")
    overlay = image.copy()
    draw = ImageDraw.Draw(overlay)
    with (args.output / "s9_apb.csv").open("w", newline="") as out:
        w = csv.writer(out)
        w.writerow(["figure", "genotype", "tRNA", "added_q_nM", "time_h",
                    "apparent_Q_fraction", "sensitivity_low", "sensitivity_high",
                    "signed_Q_signal", "signed_G_signal"])
        for trna, band in BANDS.items():
            for k, ((x, width), dose) in enumerate(zip(LANES, DOSES)):
                qy, gy = band["Q"][k], band["G"][k]
                rows = band["background_rows"]
                q = integrated(gray, x, width, qy, 6, rows, 0)
                g = integrated(gray, x, width, gy, 6, rows, 0)
                alternatives = [
                    ratio(integrated(gray, x, width, qy, h, rows, offset),
                          integrated(gray, x, width, gy, h, rows, offset))
                    for h in (4, 6, 8) for offset in (-3, 0, 3)
                ]
                alternatives = [v for v in alternatives if v is not None]
                w.writerow(["S9A", "WT", trna, dose, 48,
                            f"{ratio(q,g):.3f}" if ratio(q,g) is not None else "",
                            f"{min(alternatives):.3f}" if alternatives else "",
                            f"{max(alternatives):.3f}" if alternatives else "",
                            f"{q:.0f}", f"{g:.0f}"])
                for y, color in ((qy, (0, 160, 70)), (gy, (20, 110, 240))):
                    draw.rectangle((x-width, y-6, x+width, y+6), outline=color, width=1)
    overlay.crop((380, 160, 741, 338)).save(args.output / "s9_apb_overlay.png")


if __name__ == "__main__":
    main()
