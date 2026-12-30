"""Digitize the released Hayes Figure 3 C–E from the native-resolution crops.

Run with Python 3. Coordinates are manually read in crop pixels, where y
increases downward. The two tick positions set each panel's linear scale.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Zero and top tick positions, top tick value, and bar and upper-cap centers.
# Each pair is q minus, q plus.
PANELS = {
    "C": ("basal", 123.0, 37.5, 80.0, ((60.5, 52.0), (75.5, 70.0))),
    "D": ("leak", 123.5, 38.0, 8.0, ((61.5, 51.0), (94.5, 85.0))),
    "E": ("ATP_turnover_oxygen_equivalent", 123.5, 38.0, 60.0,
          ((59.0, 46.5), (75.5, 66.5))),
}

with (HERE / "fig3_cde.csv").open("w", newline="") as out:
    fields = ["panel", "readout", "condition", "unit", "mean", "sd_approx",
              "pixel_halfwidth", "bar_y_px", "upper_cap_y_px"]
    writer = csv.DictWriter(out, fieldnames=fields)
    writer.writeheader()
    for panel, (readout, zero, top_tick, value, bars) in PANELS.items():
        scale = value / (zero - top_tick)
        for condition, (bar, cap) in zip(("q_minus", "q_plus"), bars):
            writer.writerow({
                "panel": panel,
                "readout": readout,
                "condition": condition,
                "unit": "pmol_O2_per_s_per_million_cells",
                "mean": f"{(zero - bar) * scale:.3f}",
                "sd_approx": f"{(bar - cap) * scale:.3f}",
                "pixel_halfwidth": f"{2 * scale:.3f}",
                "bar_y_px": bar,
                "upper_cap_y_px": cap,
            })
