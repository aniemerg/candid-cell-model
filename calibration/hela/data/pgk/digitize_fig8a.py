"""Convert manually read native-pixel landmarks from Jin et al. Fig 8A to units.

The landmarks refer to fig8a_hela.png, cropped from the source JPEG. The
coordinates are approximate. They are not original experimental measurements.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Marker-center y coordinates in the source crop, at 1, 2, 3, 4, 5, 6 h.
# Each plot is calibrated to y=104.5 at zero. Top tick is y=20.
TIME_Y = {
    "glucose_consumption": {
        "HeLa-NC": (92, 87, 76.5, 69.5, 63.5, 50),
        "HeLa-siPGK1": (86, 73.5, 63, 55, 47, 37),
    },
    "lactate_generation": {
        "HeLa-NC": (95, 88, 73.5, 70, 60, 52),
        "HeLa-siPGK1": (88, 75, 65.5, 56, 48.5, 43),
    },
}
TOP_TICK = {"glucose_consumption": 4, "lactate_generation": 5}

# Top of bar and upper error-cap center in source pixels. NC bars are
# normalized to 1 by inference from the relative-rate plot.
BAR_Y = {
    "glucose_consumption": {"HeLa-NC": (46.5, 45.5), "HeLa-siPGK1": (38, 29)},
    "lactate_generation": {"HeLa-NC": (46.5, 42), "HeLa-siPGK1": (44.5, 43)},
    "PGK_activity": {"HeLa-NC": (46.5, 45.5), "HeLa-siPGK1": (89.5, 89)},
}


def write(name, fields, rows):
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    rows = []
    for analyte, conditions in TIME_Y.items():
        scale = (104.5 - 20) / TOP_TICK[analyte]
        for condition, positions in conditions.items():
            for t, y in enumerate(positions, 1):
                rows.append(dict(analyte=analyte, condition=condition, time_h=t,
                                 mean=round((104.5-y)/scale, 2), unit="umol/1e6_cells"))
    write("fig8a_hela_time.csv", ["analyte", "condition", "time_h", "mean", "unit"], rows)
    rows = []
    scale = (104.5 - 18.5) / 1.5
    for analyte, conditions in BAR_Y.items():
        for condition, (top, cap) in conditions.items():
            mean = 1.0 if condition == "HeLa-NC" else (104.5-top)/scale
            sd = (top-cap)/scale
            rows.append(dict(analyte=analyte, condition=condition,
                             relative_rate=round(mean, 2), sd_approx=round(sd, 2)))
    write("fig8a_hela_rates.csv", ["analyte", "condition", "relative_rate", "sd_approx"], rows)


if __name__ == "__main__":
    main()
