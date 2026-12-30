"""Reproduce manual readings of Rauter et al. Fig 2a/e.

Coordinates below are manually read from 3× crops of the 741×1184
PMC figure. No original fluorescence records are available in these readings.
Pixel coordinates are approximate. The original figure is not redistributed.
"""
import csv
from pathlib import Path

# Rows are (crop x, circle center y, upper cap y, lower cap y).
# The crop begins at original x=78; original y differs by panel.
PANELS = {
    "a": {
        "compartment": "cytosol", "n_cells": 23, "crop_y": 78,
        "axis_y_at_1": 244.5, "pixels_per_ratio": 63.3,
        "marks": [
            (45, 86, 46, 125), (119, 95, 54, 135),
            (204, 132, 81, 183), (288, 167, 106, 228),
            (371, 209, 124, 295), (455, 248, 150, 346),
            (539, 270, 168, 372), (623, 370, 313, 428),
            (706, 405, 373, 438), (780, 411, 382, 441),
        ],
    },
    "e": {
        "compartment": "mitochondria", "n_cells": 12, "crop_y": 656,
        "axis_y_at_1": 825.5, "pixels_per_ratio": 63.68,
        "marks": [
            (45, 120, 82, 160), (105, 233, 156, 310),
            (188, 286, 257, 314), (272, 292, 270, 315),
            (355, 301, 279, 323), (439, 306, 286, 326),
            (522, 311, 290, 332), (606, 359, 338, 382),
            (690, 408, None, None), (773, 418, None, None),
        ],
    },
}

def ratio(panel, crop_pixel_y):
    y = panel["crop_y"] + crop_pixel_y / 3
    return 1 + (panel["axis_y_at_1"] - y) / panel["pixels_per_ratio"]

def main():
    path = Path(__file__).with_name("rauter_fig2_ae.csv")
    with path.open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["panel", "compartment", "time_min_approx",
                         "mean_fret_cfp_ratio", "sd_ratio_approx",
                         "n_cells", "n_experiments"])
        for label, panel in PANELS.items():
            for x, y, upper, lower in panel["marks"]:
                time = (78 + x / 3 - 90.5) / 2.784
                sd = "" if upper is None else f"{(ratio(panel, upper)-ratio(panel, lower))/2:.2f}"
                writer.writerow([label, panel["compartment"], f"{time:.1f}",
                                 f"{ratio(panel, y):.2f}", sd,
                                 panel["n_cells"], 3])

if __name__ == "__main__":
    main()
