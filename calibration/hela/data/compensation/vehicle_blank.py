"""Estimate the obscured last vehicle baseline from the visible blue segment.

python3 vehicle_blank.py /path/to/fig-000.png. Source image extracted from
page 20 of the article using pdfimages. This is a geometric sensitivity,
not an extra measurement. No reconstruction of either earlier baseline.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from PIL import Image

a = np.array(Image.open(sys.argv[1]).convert("RGB"), dtype=float)
if a.shape != (2483, 1233, 3):
    raise ValueError("Use the original embedded image")
r, g, b = np.moveaxis(a, 2, 0)
mask = (b > 160) & (b - r > 70) & (b - g > 90) & (r < g + 16)
# Exclude blue error bars, caps and other interventions. Read the center
# of the blue connector only where it is clearly resolved.
points = []
for x in range(309, 361):
    ys = np.where(mask[189:257, x])[0] + 189
    if 0 < len(ys) <= 3:
        points.append((x, float(np.median(ys))))
m, c = np.polyfit(*np.array(points).T, 1)
# Adjacent observations spaced ~75.5 pixels. Extrapolate just left of
# resolved segment. Index 0 at the first glucose measurement.
mx = [370, 446, 521, 598, 672, 748, 825, 900, 975]
x3 = np.polyval(np.polyfit(np.arange(len(mx)), mx, 1), -1)
y3 = m * x3 + c
# Four labeled tick centers, measured in native image coordinates.
scale, offset = np.polyfit([39, 114, 188, 263], [25, 17.5, 10, 2.5], 1)
blank = scale * y3 + offset
with Path(__file__).with_name("blank_estimate.csv").open("w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["points", "x3", "y3", "slope", "intercept", "mpH_min", "allowance"])
    w.writerow([len(points), *(round(v, 5) for v in (x3, y3, m, c, blank, 0.7))])
print(f"Blank estimate {blank:.2f} mpH/min at ({x3:.1f}, {y3:.1f})")
