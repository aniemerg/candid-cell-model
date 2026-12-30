"""Convert approximate native-pixel centers in Burtnyak Fig. S7A–C to ratios.

Coordinates are manually guided estimates from the 1199×644 embedded image
on supplement page 11. See README.md for extraction and uncertainty.
"""
import argparse
import csv
import math
from pathlib import Path

TIMES = (24, 36, 48, 60, 72, 84, 96)
# Each entry is (x at 0 h, x at 96 h, y at 20 or 40, WT y, KO y).
# The common y at zero is 217 pixels. Overlapping early markers are uncertain.
PANELS = {
    "A": (100, 395, 20, (205, 196, 188, 176, 164, 146, 128),
          (205, 196, 190, 184, 177, 169, 162)),
    "B": (494, 790, 40, (210, 207, 200, 190, 180, 152, 116),
          (211, 208, 204, 199, 194, 186, 174)),
    "C": (884, 1180, 20, (202, 195, 187, 172, 156, 130, 104),
          (204, 197, 190, 182, 171, 157, 142)),
}


def ratio(y, scale):
    return (217 - y) * scale / 143


def doubling(first, last, hours):
    return math.log(2) * hours / math.log(last / first)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    points, windows = [], []
    for panel, (x0, x96, scale, wt, ko) in PANELS.items():
        for genotype, ys in (("WT", wt), ("SLC35F2_KO", ko)):
            for t, y in zip(TIMES, ys):
                points.append({"panel": panel, "genotype": genotype, "time_h": t,
                               "native_x_px": round(x0 + (x96 - x0) * t / 96),
                               "native_y_px": y,
                               "area_confluence_ratio_estimate": round(ratio(y, scale), 2)})
            for end in (48, 60):
                y0, y1 = ys[0], ys[TIMES.index(end)]
                r0, r1 = ratio(y0, scale), ratio(y1, scale)
                # ±2 px is a sensitivity illustration, not an experimental CI.
                small = doubling(ratio(y0 + 2, scale), ratio(y1 - 2, scale), end - 24)
                large = doubling(ratio(y0 - 2, scale), ratio(y1 + 2, scale), end - 24)
                windows.append({"panel": panel, "genotype": genotype,
                                "start_h": 24, "end_h": end,
                                "area_based_doubling_h": round(doubling(r0, r1, end - 24), 1),
                                "pixel_sensitivity_low_h": round(small, 1),
                                "pixel_sensitivity_high_h": round(large, 1)})
    write_csv(args.out / "hela_s7_digitized.csv", points)
    write_csv(args.out / "area_growth_sensitivity.csv", windows)


if __name__ == "__main__":
    main()
