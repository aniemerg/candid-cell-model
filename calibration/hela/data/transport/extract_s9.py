"""Digitize only Burtnyak et al. SI Fig S9 from the supplement PDF.

Usage: python3 extract_s9.py /path/to/pnas.2425364122.sapp.pdf OUTPUT_DIR
Requires Pillow and Poppler's pdfimages. No other supplement pages are read.
Coordinates refer to the native 1199 x 1027 embedded Fig S9 raster, top left
origin. Output is approximate figure digitization, not underlying raw data.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import tempfile

from PIL import Image, ImageDraw


# Each tuple is dose in nM and a hand-located marker center in native pixels.
# Colors are in the source legend. Absence of a marker is not a zero.
SERIES = {
    ("WT", "media", "q"): [(25, 498, 641), (100, 554, 580), (250, 590, 562)],
    ("WT", "media", "Q"): [(100, 554, 676), (250, 590, 673)],
    ("SLC35F2_KO", "media", "q"): [
        (5, 888, 624), (10, 916, 614), (25, 952, 597),
        (100, 1008, 574), (250, 1044, 558)],
    ("WT", "cytosol", "q"): [
        (5, 431, 941), (10, 459, 936), (25, 495, 905),
        (100, 550, 863), (250, 587, 863)],
    ("WT", "cytosol", "Q"): [
        (5, 431, 953), (10, 459, 947), (25, 495, 935),
        (100, 550, 935), (250, 587, 935)],
    ("WT", "cytosol", "Q5MP"): [
        (25, 495, 923), (100, 550, 917), (250, 587, 921)],
    ("SLC35F2_KO", "cytosol", "q"): [
        (10, 911, 944), (25, 948, 942), (100, 1003, 928), (250, 1039, 904)],
    ("SLC35F2_KO", "cytosol", "Q"): [
        (10, 911, 956), (25, 948, 949), (100, 1004, 939), (250, 1039, 938)],
}

# Major y-axis ticks in log10(pmol) units, independently read per panel.
# Source axes are 0.01 to 1000 pmol. These are pixel center coordinates.
AXES = {
    ("WT", "media"): (370, 645, 720, 537),
    ("SLC35F2_KO", "media"): (824, 1100, 720, 537),
    ("WT", "cytosol"): (367, 643, 964, 781),
    ("SLC35F2_KO", "cytosol"): (820, 1095, 964, 781),
}


def matches(rgb, species):
    r, g, b = rgb
    if species == "q":
        return r > 180 and g < 75 and b < 75
    if species == "Q":
        return b > 160 and g < 90 and r < 90
    return r > 200 and 85 < g < 190 and b < 120


def marker_center(image, species, x, y):
    # A small window around the square/triangle/circle excludes nearby
    # connecting lines and error-bar caps. Pixel centers are averaged.
    points = [(i, j) for j in range(y - 2, y + 3)
              for i in range(x - 2, x + 3)
              if matches(image.getpixel((i, j)), species)]
    if not points:
        raise ValueError(f"No {species} marker near {(x, y)}")
    return (sum(p[0] for p in points) / len(points),
            sum(p[1] for p in points) / len(points))


def read_image(pdf, tmp):
    prefix = str(Path(tmp) / "figure")
    subprocess.run(["pdfimages", "-f", "12", "-l", "12", "-png", str(pdf), prefix],
                   check=True)
    base = Image.open(prefix + "-000.png").convert("RGB")
    mask = Image.open(prefix + "-001.png").convert("L")
    if base.size != (1199, 1027) or mask.size != base.size:
        raise ValueError("Unexpected source image geometry")
    return Image.composite(base, Image.new("RGB", base.size, "white"), mask)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("pdf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        image = read_image(args.pdf, tmp)
    overlay = image.copy().convert("RGB")
    draw = ImageDraw.Draw(overlay)
    with (args.output / "s9_lcms.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["figure", "genotype", "compartment", "analyte",
                         "added_q_nM", "time_h", "reported_pmol",
                         "marker_x_px", "marker_y_px"])
        for (genotype, compartment, species), markers in SERIES.items():
            x0, x1, y0, y1 = AXES[genotype, compartment]
            for dose, x, y in markers:
                cx, cy = marker_center(image, species, x, y)
                # y0 represents 10^-2 and y1 represents 10^3 pmol.
                log_amount = -2 + 5 * (y0 - cy) / (y0 - y1)
                amount = 10 ** log_amount
                expected_x = x0 + (x1 - x0) * math.log10(dose) / 3
                if abs(cx - expected_x) > 3:
                    raise ValueError(f"Dose/marker mismatch: {genotype} {dose}: {cx}")
                writer.writerow(["S9B" if genotype == "WT" else "S9C",
                                 genotype, compartment, species, dose, 48,
                                 f"{amount:.3g}", f"{cx:.2f}", f"{cy:.2f}"])
                draw.ellipse((cx-5, cy-5, cx+5, cy+5), outline=(0, 150, 100), width=1)
    overlay.crop((350, 525, 1120, 980)).save(args.output / "s9_overlay.png")


if __name__ == "__main__":
    main()
