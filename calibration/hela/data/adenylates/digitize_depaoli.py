"""Approximate Depaoli Fig. 2E and B/D from the embedded PDF image.

Download the open article at the URL in energetics.md, then use
pdfimages -f 22 -l 22 article.pdf /tmp/dep
and pass /tmp/dep-000.ppm. No image is distributed here. The original
embedded figure is 1672 by 2099 pixels. Axis coordinates below refer to
that image, not the smaller separately served JPEG. The B marker peaks
are candidates, with overlaps and false splits possible. D is too dense
for individual-cell recovery. Do not treat candidates as independent
biological replicates.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent


def read_ppm(path):
    with path.open("rb") as f:
        if f.readline().strip() != b"P6":
            raise ValueError("Expected binary RGB PPM from pdfimages")
        w, h = map(int, f.readline().split())
        if f.readline().strip() != b"255" or (w, h) != (1672, 2099):
            raise ValueError("Expected 1672 × 2099 image with 8-bit channels")
        return np.frombuffer(f.read(), dtype=np.uint8).reshape(h, w, 3)


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def marker_candidates(mask, x0, y0):
    d = ndi.distance_transform_edt(mask)
    peaks = (d == ndi.maximum_filter(d, size=7)) & (d >= 2)
    labs, n = ndi.label(peaks)
    return [(x + x0, y + y0) for y, x in
            ndi.center_of_mass(d, labs, range(1, n + 1))]


def trace_at_x(gray, x, anchors, tolerance, radius=1):
    # Approximate anchors choose the trace where legend and glucose overlap.
    guess = float(np.interp(x, [a for a, _ in anchors], [b for _, b in anchors]))
    lo, hi = max(0, int(guess - tolerance)), min(gray.shape[0], int(guess + tolerance + 1))
    yy, xx = np.where(gray[lo:hi, max(0, x - radius):x + radius + 1] < 85)
    if not len(yy):
        return float("nan")
    return float(np.median(yy + lo))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("ppm", type=Path)
    args = parser.parse_args()
    rgb = read_ppm(args.ppm).astype(float)
    gray = rgb @ np.array([.299, .587, .114])
    # The solid ATP trace in E and dashed glucose trace are manually tracked
    # through the legend. Anchor coordinates are approximate, not data values.
    atp_anchors = [(1180,260),(1265,259),(1280,265),(1290,260),(1300,240),
                   (1310,218),(1320,200),(1330,191),(1340,186),(1350,183),
                   (1370,182),(1390,185),(1400,187),(1410,192),(1420,209),
                   (1430,252),(1440,294),(1450,323),(1460,344),(1470,357),
                   (1480,368),(1490,376),(1500,384),(1510,391),(1520,398),
                   (1530,406),(1540,415)]
    glu_anchors = [(1180,263),(1220,258),(1265,255),(1275,263),(1280,283),
                   (1285,375),(1290,408),(1300,419),(1400,419),(1540,416)]
    rows = []
    for t in range(0, 531, 5):
        x = int(round(1246 + t * 33 / 60))
        atp_y = trace_at_x(gray, x, atp_anchors, 7)
        glu_y = trace_at_x(gray, x, glu_anchors, 5, radius=3) if 55 <= t <= 500 else float("nan")
        rows.append({"time_after_switch_s": t, "x_px": x,
                     "mito_atp_ratio": round(1 + (260 - atp_y) / 650, 5),
                     "cyt_glucose_ratio": (round(1 + (260 - glu_y) / 650, 5)
                                           if np.isfinite(glu_y) else "")})
        
    # The traces overlap before the glucose transition and at the end.
    # Interpolate only internal dashed-line gaps after trace separation.
    valid = [i for i, r in enumerate(rows) if r["cyt_glucose_ratio"] != ""]
    if valid:
        values = np.interp(np.arange(valid[0], valid[-1] + 1), valid,
                           [rows[i]["cyt_glucose_ratio"] for i in valid])
        for i, v in zip(range(valid[0], valid[-1] + 1), values):
            rows[i]["cyt_glucose_ratio"] = round(float(v), 5)
    write_csv(HERE / "depaoli_fig2e.csv", rows)
    b = gray[716:762, 175:490] < 60
    pts = marker_candidates(b, 175, 716)
    rows = [{"candidate": i + 1, "x_px": round(x, 2), "y_px": round(y, 2),
             "onset_s": round((x - 110) * 500 / 386, 2)}
            for i, (x, y) in enumerate(sorted(pts))]
    write_csv(HERE / "depaoli_fig2b_candidates.csv", rows)
    # D points overlap strongly. Retain the bounding range of colored ink
    # rather than claiming one extracted point per cell.
    z = rgb[716:762, 605:650]
    red = (z[:,:,0] > 100) & (z[:,:,0] > 1.6*z[:,:,1]) & (z[:,:,0] > 1.6*z[:,:,2])
    yy, xx = np.where(red)
    xlo, xhi = float(xx.min()+605), float(xx.max()+605)
    meta = {
        "source": "Depaoli 2018 Fig. 2B, D, E, embedded image in PDF page 22",
        "source_url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC6456002.1/PMC6456002.1.pdf",
        "image_size_px": [1672, 2099],
        "panel_E": {"x_zero_min": 1180, "pixels_per_min": 33,
                    "switch_x": 1246, "y_ratio_1": 260, "pixels_per_ratio": 650,
                    "sampling_s": 5, "trace_tolerance_px": [7, 5],
                    "note": "Manual anchor-guided extraction; overlapping lines and legend limit precision."},
        "panel_B": {"reported_cells": 76, "detected_candidates": len(pts),
                    "x_zero_s": 110, "pixels_per_500s": 386,
                    "note": "Overlapping markers can merge or split. Candidate count is not the sample size."},
        "panel_D": {"reported_cells": 74, "red_ink_x_range_px": [xlo, xhi],
                    "approx_ink_onset_range_s": [(xlo-598)*500/386, (xhi-598)*500/386],
                    "note": "Ink bounds include marker radius; individual points cannot be resolved."},
    }
    # Fig. 2I is a separate siRNA experiment. These are manually read
    # pixel coordinates of the bars and outer SEM whiskers in the same
    # full-resolution image. Graphical estimates, not raw data.
    group_rows = []
    for condition, peak_y, peak_sem_y, min_y, min_sem_y in [
        ("siControl", 1135, 1100, 1292, 1298),
        ("siHK1/2", 1286, 1274, 1274, 1285),
    ]:
        peak = (1386 - peak_y) * .06 / (1386 - 1075)
        peak_sem = (peak_y - peak_sem_y) * .06 / (1386 - 1075)
        minimum = -(min_y - 1075) * .4 / (1386 - 1075)
        min_sem = (min_sem_y - min_y) * .4 / (1386 - 1075)
        group_rows.append(dict(condition=condition, peak_delta_ratio=round(peak, 4),
                               peak_sem=round(peak_sem, 4),
                               minimum_delta_ratio=round(minimum, 4),
                               minimum_sem=round(min_sem, 4),
                               reported_n= "12/53" if condition == "siControl" else "14/58"))
    write_csv(HERE / "depaoli_fig2i.csv", group_rows)
    meta["panel_I"] = {
        "source": "Manually read Fig. 2I bar tops and SEM whiskers",
        "peak_axis_y_px": [1075, 1386], "peak_axis_values": [0.06, 0],
        "minimum_axis_y_px": [1075, 1386], "minimum_axis_values": [0, -0.4],
        "note": "Separate siRNA experiment, graphical approximations. Error bars are SEM."
    }
    (HERE / "depaoli_extraction.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main()
