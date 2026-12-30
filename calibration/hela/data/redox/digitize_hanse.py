"""Digitize Hanse et al. 2017 Fig. 1d from its open article PDF.

Use pdfimages -f 14 -l 14 article.pdf /tmp/hanse and pass the resulting
2100 × 2018 RGB PPM. The plot uses % M+1 enrichment. The gray lactate
whiskers at 6 and 12 h cannot be separated reliably from their markers.
"""
import csv
import sys
from pathlib import Path

POINTS = [
    ("malate", 3, 1356, 1247, True),
    ("malate", 6, 1554, 1229, True),
    ("malate", 12, 1950, 1224, True),
    ("lactate", 3, 1356, 1454, True),
    ("lactate", 6, 1554, 1447, False),
    ("lactate", 12, 1950, 1323, False),
]


def main(path):
    with open(path, "rb") as f:
        if f.readline().strip() != b"P6":
            raise ValueError("Expected RGB PPM")
        w, h = map(int, f.readline().split())
        if f.readline().strip() != b"255" or (w, h) != (2100, 2018):
            raise ValueError("Unexpected image size")
        data = f.read()

    def brightness(x, y):
        i = 3 * (y*w+x)
        return sum(data[i:i+3]) / 3

    rows = []
    for metabolite, time, x, center, has_whisker in POINTS:
        # Verify the anchor is on the plotted marker.
        if brightness(x, center) > 190:
            raise ValueError("Marker anchor does not match source image")
        top = bottom = None
        if has_whisker:
            dark = [y for y in range(center-40, center+41) if brightness(x, y) < 100]
            top, bottom = min(dark), max(dark)
            center = (top+bottom)/2
        mean = (1890-center) / ((1890-1108)/25)
        sd = ((bottom-top)/2 / ((1890-1108)/25)) if has_whisker else None
        rows.append([metabolite, time, round(mean, 1),
                     round(sd, 1) if sd is not None else "", x, center])
    with Path(__file__).with_name("hanse_fig1d.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metabolite", "time_h", "mean_M1_percent", "sd_percentage_points",
                    "x_px", "center_y_px"])
        w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1])
