"""Approximate Chornyi Fig. 1A cytosolic Peredox means and SDs.

Pass the RGB PPM extracted with
  pdfimages -f 4 -l 4 article.pdf /tmp/chornyi
from the open author PDF cited in held.md. The panel is part of the
1422 × 1884 pixel page image. No source image is redistributed.
"""
import csv
import statistics
import sys
from pathlib import Path

# Marker columns and approximate row centers from the plotted gray curve.
POINTS = [
    (.01, 150, 408, 31), (.1, 396, 401, 17), (1, 642, 409, 56),
    (5, 813, 374, 61), (10, 887, 283, 65), (50, 1059, 122, 58),
    (100, 1133, 83, 55), (1000, 1379, 65, 48),
]


def read_ppm(path):
    with open(path, "rb") as f:
        if f.readline().strip() != b"P6":
            raise ValueError("Expected RGB PPM")
        w, h = map(int, f.readline().split())
        if f.readline().strip() != b"255" or (w, h) != (1422, 1884):
            raise ValueError("Unexpected image size or depth")
        return f.read(), w, h


def whisker(data, w, h, x, center):
    # Fill one- or two-pixel gaps introduced by JPEG compression.
    dark = []
    for y in range(max(0, center - 75), min(h, center + 76)):
        pos = 3 * (y * w + x)
        if sum(data[pos:pos+3]) < 300:
            dark.append(y)
    runs = []
    for y in dark:
        if not runs or y - runs[-1][-1] > 3:
            runs.append([y])
        else:
            runs[-1].append(y)
    run = min(runs, key=lambda a: min(abs(y - center) for y in a))
    return run[0], run[-1]


def main():
    data, w, h = read_ppm(sys.argv[1])
    # Axis ticks in the image at 1000, 1500, and 2000 ps.
    slope, intercept = statistics.linear_regression([1000, 1500, 2000], [649, 420, 192])
    out = Path(__file__).with_name("chornyi_fig1a.csv")
    with out.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["lactate_pyruvate_ratio", "mean_lifetime_ps", "sd_lifetime_ps",
                         "n_cells", "x_px", "upper_whisker_y_px", "lower_whisker_y_px"])
        for ratio, x, center, n in POINTS:
            top, bottom = whisker(data, w, h, x, center)
            mean = ((top + bottom) / 2 - intercept) / slope
            sd = (bottom - top) / (2 * abs(slope))
            writer.writerow([ratio, round(mean), round(sd), n, x, top, bottom])


if __name__ == "__main__":
    main()
