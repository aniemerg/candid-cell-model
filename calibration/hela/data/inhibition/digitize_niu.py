"""Convert manually located Niu Fig 2b bar and SD-cap coordinates.

The coordinates refer to the original 708 x 488 Fig2_HTML.jpg.
The figure reports lactate normalized to vehicle. Vehicle is defined as 1.
"""
import csv
from pathlib import Path

BASE_Y = 458.5
TOP_Y = 291.25
TOP_VALUE = 1.2
# treatment, top of bar y, upper SD cap y
POINTS = [
    ("vehicle", 318.5, 305),
    ("oxamate_50mM", 434.75, 423),
    ("GSK_75uM", 422.5, 419.5),
]

if __name__ == "__main__":
    scale = TOP_VALUE / (BASE_Y - TOP_Y)
    with Path(__file__).with_name("niu_fig2b.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["condition", "mean_relative_lactate", "SD_relative_lactate_approx"])
        for treatment, top, cap in POINTS:
            w.writerow([treatment, round((BASE_Y - top) * scale, 2),
                        round((top - cap) * scale, 2)])
