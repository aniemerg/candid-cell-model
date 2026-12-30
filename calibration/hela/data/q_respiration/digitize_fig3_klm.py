"""Digitize Hayes Figure 3 K–M from manually read native crop coordinates."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Zero and upper tick y, upper tick value, and bar and upper-cap centers.
PANELS = {
    "K": ("ATP_per_O", "ratio", 114.0, 22.5, 4.0,
          ((51.25, 44.25), (52.0, 48.25))),
    "L": ("rate_of_ATP_synthase_as_labelled", "nmol_O2_per_mL_per_min",
          119.25, 28.0, 8.0, ((71.0, 65.5), (57.25, 50.25))),
    "M": ("CellTiter_Glo", "RLU", 119.25, 27.5, 600.0,
          ((84.25, 77.75), (50.75, 44.75))),
}

with (HERE / "fig3_klm.csv").open("w", newline="") as out:
    fields = ["panel", "readout", "condition", "unit", "mean", "sd_approx",
              "pixel_halfwidth", "bar_y_px", "upper_cap_y_px"]
    writer = csv.DictWriter(out, fieldnames=fields)
    writer.writeheader()
    for panel, (readout, unit, zero, tick, value, bars) in PANELS.items():
        scale = value / (zero - tick)
        for condition, (bar, cap) in zip(("q_minus", "q_plus"), bars):
            writer.writerow({
                "panel": panel,
                "readout": readout,
                "condition": condition,
                "unit": unit,
                "mean": f"{(zero - bar) * scale:.3f}",
                "sd_approx": f"{(bar - cap) * scale:.3f}",
                "pixel_halfwidth": f"{2 * scale:.3f}",
                "bar_y_px": bar,
                "upper_cap_y_px": cap,
            })
