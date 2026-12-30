"""Digitize Jin et al. HeLa Fig 11D, 12C, 13C and selected Fig 11 points.

Source JPEGs are the native PMC images. Coordinates refer to their pixels.
Requires numpy and Pillow. Outputs are approximate image-derived values.
"""
import csv
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
# Axis x, top tick (1.5), baseline (0), glucose and lactate bar-pair x ranges.
# Pixel ranges are half-open. These were read from the published figures.
SPEC = {
    11: [(33,439,526,[(44,89),(109,155)]),
         (218,432,519,[(228,274),(294,340)]),
         (404,432,519,[(414,460),(480,526)]),
         (578,434,521,[(588,634),(654,700)])],
    12: [(53,388,500,[(66,125),(150,208)]),
         (288,385,497,[(302,360),(385,443)]),
         (513,388,500,[(526,585),(610,668)])],
    13: [(39,319,405,[(49,95),(114,159)]),
         (222,318,404,[(232,278),(297,342)]),
         (401,319,405,[(411,457),(476,521)]),
         (578,314,400,[(588,634),(653,698)])],
}
LEVELS = {11: (2,4,6,8), 12: (0,1,2), 13: (12,25,45,55)}
AXES = {11: ("glucose", "mM"), 12: ("glutamine", "mM"),
        13: ("cell_density", "1e4_cells_per_well")}


def write(name, rows):
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def bar_landmarks(a, lo, hi, yt, yb):
    scale = (yb-yt)/1.5
    frac = (a[:,lo+2:hi-2] < 100).mean(axis=1)
    top = next(y for y in range(round(yb-1.3*scale), round(yb-.78*scale))
               if frac[y] > .65)
    center = (lo+hi)//2
    cap_frac = (a[:,center-3:center+4] < 100).mean(axis=1)
    caps = [y for y in range(top-10,top) if cap_frac[y] > .55]
    cap = min(caps) if caps else None
    return top, cap, scale


def bars():
    rows = []
    for fig, panels in SPEC.items():
        a = np.asarray(Image.open(HERE / f"source_fig{fig}.jpg").convert("L"))
        axis, unit = AXES[fig]
        for level, (_, yt, yb, pairs) in zip(LEVELS[fig], panels):
            for analyte, (left,right) in zip(("glucose_consumption", "lactate_generation"),pairs):
                mid = (left+right)//2
                nc, nc_cap, scale = bar_landmarks(a,left,mid,yt,yb)
                for condition, lo, hi in (("HeLa-NC",left,mid),("HeLa-siPGK1",mid,right)):
                    top, cap, scale = bar_landmarks(a,lo,hi,yt,yb)
                    value = 1.0 if condition == "HeLa-NC" else 1+(nc-top)/scale
                    distance = None if cap is None else top-cap
                    resolved = distance is not None and distance >= 2
                    rows.append(dict(figure=f"{fig}{'D' if fig==11 else 'C'}",
                        axis=axis, level=level, level_unit=unit, analyte=analyte,
                        condition=condition, relative_rate=round(value, 3),
                        sd_approx=round(distance/scale,3) if resolved else "",
                        cap_status="approximate" if resolved else "unresolved",
                        pixel_halfwidth=round(2/scale,3),
                        bar_top_y=top, upper_cap_y=cap if cap is not None else ""))
    write("relative_rates.csv", rows)


# Selected visually distinguishable marker centers in Fig 11 at 8 mM glucose.
# B and C have different ordinate scales. The overlapping B endpoint is omitted.
POINTS = {
    "glucose_consumption": (238,17.6,[(3,202,195),(4,183,178),(5,172,167)]),
    "lactate_generation": (380,11.0,[(3,341,346),(4,329,334),(6,305,310)]),
}


def selected_points():
    rows=[]
    for analyte,(yb,scale,points) in POINTS.items():
        for t,nc,si in points:
            for condition,y in (("HeLa-NC",nc),("HeLa-siPGK1",si)):
                rows.append(dict(figure="11B" if analyte=="glucose_consumption" else "11C",
                    glucose_mM=8,analyte=analyte,condition=condition,time_h=t,
                    cumulative=round((yb-y)/scale,2),unit="umol/1e6_cells",
                    pixel_halfwidth=round(2/scale,2),marker_y=y))
    write("fig11_selected_points.csv",rows)


if __name__ == "__main__":
    bars()
    selected_points()
