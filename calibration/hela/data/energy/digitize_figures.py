"""Reproduce approximate graph readings from manually located pixel centers.

No lactate values from Mulukutla Fig 3B are included. The source images are
not distributed. See README.md for rasterization and limitations.
"""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parent

# PLOS figure 3A, original 936 x 1757 raster, top panel only.
# Pixel centers of diamond (HG history) and square (LG history).
# X axis breaks between 6 and 25 mM. The text's nominal intermediate doses
# are approximate and differ from the centers read from the plot.
glucose_points = [
    (0.6, 234, 616, 602),
    (2, 355, 251, 493),
    (3, 435, 183, 485),
    (4.5, 515, 159, 501),
    (25, 844, 167, 183),
]
with (OUT / "mulukutla_glucose.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["nominal_glucose_mM", "plot_glucose_mM_estimate", "history",
                "glucose_uptake_mmol_per_1e9_cells_h",
                "glucose_uptake_nmol_per_1e6_cells_h"])
    for nominal, x, hg_y, lg_y in glucose_points:
        plot_x = nominal if nominal in (0.6, 25) else (x - 193) / 69.7
        for history, y in [("HG", hg_y), ("LG", lg_y)]:
            rate = 0.4 * (705 - y) / (705 - 32)
            w.writerow([nominal, round(plot_x, 2), history, round(rate, 3),
                        round(rate * 1000, 1)])

# Abdeen Fig 4, final passage X. Manually read marker centers on a
# 300 dpi PDF raster cropped as described in README.md. The time spacing
# is inferred from the 96 h passage duration and plotted horizontal spacing.
# y coordinates refer to abdeen-fig4.png, a crop of the original raster.
passage_points = [
    (0, 1083, 629, 829),
    (24, 1038, 675, 800),
    (48, 960, 725, 733),
    (72, 864, 755, 693),
    (96, 882, 760, 688),
]
with (OUT / "abdeen_passage_x.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["time_h_estimate", "living_cells_per_mL_estimate",
                "glucose_g_per_L_estimate", "lactate_g_per_L_estimate"])
    for t, cell_y, glucose_y, lactate_y in passage_points:
        cells = (1129 - cell_y) / 21.3 * 1e5
        glucose = (829 - glucose_y) / 50
        lactate = (829 - lactate_y) / 50
        w.writerow([t, round(cells, -4), round(glucose, 1), round(lactate, 1)])
