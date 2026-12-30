"""Convert manually located Leippe Fig S2 bar and SD-cap pixels to RLU.

Reference raster is ao4c04190_si_001.pdf page 2 rendered with
pdftoppm -f 2 -l 2 -r 150 -png. Coordinates are on the 1275 x 1650 image.
The cap is the upper SD endpoint. Very short control bars have poor resolution.
"""
import csv
from pathlib import Path

BASE_Y = 1211
TOP_Y = 912
TOP_RLU = 1_500_000
# cells/well, glucose mM, bar-outline center y, upper SD-cap center y
POINTS = [
    (40000, 0, 1206, 1204),
    (40000, 5, 1089, 1062.5),
    (40000, 10, 1079, 1063),
    (40000, 15, 1061, 1043.5),
    (40000, 20, 1053.5, 1026.5),
    (50000, 0, 1205, 1200),
    (50000, 5, 1056, 1033.5),
    (50000, 10, 1019, 1003.5),
    (50000, 15, 1004, 980),
    (50000, 20, 996, 972.5),
]

if __name__ == "__main__":
    scale = TOP_RLU / (BASE_Y - TOP_Y)
    with Path(__file__).with_name("leippe_fig_s2.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cells_per_well", "glucose_added_mM", "mean_RLU_approx", "SD_RLU_approx"])
        for cells, glucose, top, cap in POINTS:
            w.writerow([cells, glucose, round((BASE_Y - top) * scale, -3),
                        round((top - cap) * scale, -3)])
