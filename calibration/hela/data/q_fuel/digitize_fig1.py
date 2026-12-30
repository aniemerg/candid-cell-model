"""Digitize the released Hayes Figure 1 panels from native-resolution crops.

Run with Python 3, Pillow and NumPy. Coordinates are local to each crop.
The C markers and E upper error caps are manually located. Bar tops are
located from the first dark horizontal run near a manually identified top.
"""
import csv
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent

# Zero and scale are in native crop pixels. A larger y is a smaller value.
# Each bar has a horizontal interior range and an approximate top y.
PANELS = {
    "E": ("LDH_activity", "delta_A_per_min_per_mg", "lysate_activity",
          166, 50 / 134, [(71, 110, 72), (130, 169, 97)]),
    "F": ("glucose", "mM", "remaining", 164, 15 / 131,
          [(74, 118, 57), (138, 181, 46)]),
    "G": ("lactate", "mM", "produced", 154, 12.5 / 126,
          [(75, 116, 36), (133, 174, 56)]),
    "H": ("glutamine", "mM", "remaining", 154, 0.8 / 112,
          [(75, 115, 74), (133, 174, 42)]),
    "I": ("glutamate", "mM", "produced", 152, 1.25 / 130,
          [(77, 120, 46), (137, 180, 48)]),
    "J": ("ammonia", "mM", "produced", 153, 2 / 134,
          [(75, 116, 51), (133, 174, 58)]),
}
# Upper cap centers in E are distinguishable from the bar tops.
CAP_Y = {"E": (62.5, 91.0)}


def bar_center(image, left, right, near):
    dark_fraction = (image[:, left + 4:right - 4] < 110).mean(axis=1)
    candidates = [y for y in range(near - 5, near + 6) if dark_fraction[y] > 0.7]
    first = candidates[0]
    run = [first]
    for y in candidates[1:]:
        if y != run[-1] + 1:
            break
        run.append(y)
    return sum(run) / len(run)


def write_bars():
    columns = ["panel", "analyte", "condition", "readout", "unit", "mean",
               "sd_approx", "sd_status", "pixel_halfwidth", "bar_y_px",
               "upper_cap_y_px"]
    with (HERE / "fig1_bars.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=columns)
        writer.writeheader()
        for panel, (analyte, unit, readout, zero, scale, bars) in PANELS.items():
            image = np.asarray(Image.open(HERE / f"source_{panel}.png").convert("L"))
            for index, (left, right, near) in enumerate(bars):
                top = bar_center(image, left, right, near)
                cap = CAP_Y.get(panel, (None, None))[index]
                writer.writerow({
                    "panel": panel,
                    "analyte": analyte,
                    "condition": ("q_minus", "q_plus")[index],
                    "readout": readout,
                    "unit": unit,
                    "mean": f"{(zero - top) * scale:.4f}",
                    "sd_approx": "" if cap is None else f"{(top - cap) * scale:.4f}",
                    "sd_status": "unresolved" if cap is None else "approximate_upper_cap",
                    "pixel_halfwidth": f"{2 * scale:.4f}",
                    "bar_y_px": top,
                    "upper_cap_y_px": "" if cap is None else cap,
                })


def write_counts():
    # Manually read marker centers. Overlap makes days 1 and 2 inseparable.
    x = (75.5, 128.5, 181.0, 233.5, 286.0)
    ys = {
        "q_plus": (160.0, 152.0, 131.5, 104.0, 81.0),
        "q_minus": (160.0, 152.0, 138.5, 113.0, 84.0),
    }
    columns = ["day", "condition", "million_cells_per_ml", "pixel_halfwidth",
               "marker_x_px", "marker_y_px", "overlap"]
    with (HERE / "fig1c_counts.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=columns)
        writer.writeheader()
        for day, marker_x in enumerate(x, 1):
            for condition, marker_ys in ys.items():
                marker_y = marker_ys[day - 1]
                writer.writerow({
                    "day": day,
                    "condition": condition,
                    "million_cells_per_ml": f"{(173.5 - marker_y) / 130:.4f}",
                    "pixel_halfwidth": f"{2 / 130:.4f}",
                    "marker_x_px": marker_x,
                    "marker_y_px": marker_y,
                    "overlap": "yes" if day <= 2 else "partial" if day == 5 else "no",
                })


if __name__ == "__main__":
    write_bars()
    write_counts()
