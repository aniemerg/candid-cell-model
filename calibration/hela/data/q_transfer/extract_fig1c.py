"""Estimate Q/(Q+G) from the HeLa gel in Tuorto et al. 2018 Fig 1C.

Input is the unmodified embedded JPEG extracted from page 2 of the cited PDF.
Coordinates are native pixels, origin upper left, half-open intervals.
Requires numpy and Pillow. Run from any directory.
"""
import csv
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
LANES = [("S", ""), ("SF", ""), ("q", 0.2), ("q", 2), ("q", 20),
         ("q", 200), ("q", 2000)]
EDGES = [0, 51, 101, 151, 204, 255, 305, 355]
# Each band is (signal y interval, upper background y interval, lower background y interval).
GEOMETRIES = {
    "central": (((23, 52), (16, 21), (54, 59)), ((63, 96), (55, 61), (98, 105))),
    "narrow": (((26, 48), (11, 16), (54, 59)), ((68, 92), (55, 61), (98, 105))),
    "wide": (((20, 55), (7, 14), (56, 62)), ((61, 98), (52, 59), (100, 108))),
}
METHODS = ("linear_local", "linear_constant", "density_local")


def integrate(a, x0, x1, geometry, method):
    (y0, y1), (u0, u1), (d0, d1) = geometry
    strip = a[:, x0:x1]
    upper = strip[u0:u1].mean(axis=0)
    lower = strip[d0:d1].mean(axis=0)
    if method == "linear_constant":
        background = np.full((y1-y0, x1-x0), (upper.mean()+lower.mean())/2)
    else:
        f = (np.arange(y0, y1) - (u0+u1-1)/2) / ((d0+d1-1)/2 - (u0+u1-1)/2)
        background = upper[None, :] + f[:, None] * (lower-upper)[None, :]
    signal = strip[y0:y1]
    if method == "density_local":
        # A sensitivity calculation. Eight-bit JPEG intensity is not calibrated optical density.
        value = np.log((background+1)/(signal+1)).sum()
    else:
        value = (background-signal).sum()
    return float(max(value, 0))


def main():
    a = np.asarray(Image.open(HERE / "hela_fig1c_gel.jpg").convert("L"), dtype=float)
    if a.shape != (110, 355):
        raise ValueError(f"Unexpected source shape {a.shape}")
    rows = []
    for name, (condition, dose), left, right in zip(
        range(len(LANES)), LANES, EDGES, EDGES[1:]
    ):
        for trim in (0, 3, 7):
            x0, x1 = left + trim, right - trim
            for geometry, bands in GEOMETRIES.items():
                for method in METHODS:
                    q, g = [integrate(a, x0, x1, b, method) for b in bands]
                    rows.append(dict(lane=name, condition=condition, q_nM=dose,
                                     x0=x0, x1=x1, trim=trim,
                                     geometry=geometry, method=method,
                                     Q_signal=q, G_signal=g,
                                     Q_fraction=q/(q+g) if q+g else ""))
    with (HERE / "fig1c_sensitivity.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    central = [r for r in rows if r["trim"] == 0 and r["geometry"] == "central"
               and r["method"] == "linear_local"]
    with (HERE / "fig1c_hela.csv").open("w", newline="") as f:
        fields = ["condition", "q_nM", "Q_fraction", "sensitivity_min", "sensitivity_max"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in central:
            alt = [z["Q_fraction"] for z in rows if z["lane"] == r["lane"] and z["Q_fraction"] != ""]
            w.writerow(dict(condition=r["condition"], q_nM=r["q_nM"],
                            Q_fraction=round(r["Q_fraction"], 4),
                            sensitivity_min=round(min(alt), 4) if alt else "",
                            sensitivity_max=round(max(alt), 4) if alt else ""))


if __name__ == "__main__":
    main()
