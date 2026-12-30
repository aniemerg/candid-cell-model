"""Reconstruct approximate Mulukutla Fig. 3B readings from recorded pixels.

Source raster and crop instructions are in mulukutla_lactate_notes.md.
The pixel readings refer to the bottom panel crop, not the full image.
"""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parent
# (nominal dose, diamond center y, square center y, diamond error endpoints,
#  square error endpoints). Pixel coordinates measured in the 3B crop.
POINTS = [
    (0.6, 589, 645, (565, 613), (631, 659)),
    (2, 305, 540, (273, 336), (527, 553)),
    (3, 237, 542, (190, 284), (528, 557)),
    (4.5, 232, 550, (211, 253), (507, 592)),
    (25, 234, 263, None, None),
]
# Affine calibration from centers of the 0.1, 0.3, 0.5 and 0.7 labels.
# The graph has no drawn horizontal grid or tick marks. Reading glyph
# centers introduces a systematic uncertainty of roughly 0.01–0.02.
def rate(y):
    return (742.65 - y) / 938.5


with (OUT / "mulukutla_lactate.csv").open("w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["nominal_glucose_mM", "history", "lactate_mmol_per_1e9_cells_h",
                "lactate_nmol_per_1e6_cells_h", "bar_low_mmol_per_1e9_cells_h",
                "bar_high_mmol_per_1e9_cells_h", "center_y_px"])
    for dose, hg, lg, he, le in POINTS:
        for history, y, ends in (("HG", hg, he), ("LG", lg, le)):
            q = rate(y)
            low, high = (rate(ends[1]), rate(ends[0])) if ends else ("", "")
            w.writerow([dose, history, round(q, 3), round(1000*q, 1),
                        round(low, 3) if ends else "", round(high, 3) if ends else "", y])
