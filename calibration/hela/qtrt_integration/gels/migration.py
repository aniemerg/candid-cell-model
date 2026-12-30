"""Read the migration of dark signal in the embedded HeLa Asn strips.

The input is Zhang et al. 2020, RNA, doi:10.1261/rna.075556.120,
supplementary figure S2. This is a reading of a displayed JPEG in native
pixel coordinates. Only point statistics leave the process. No intensity
ratio is used to estimate the number of modified molecules.
"""

import argparse
import csv
import hashlib
import io
import itertools
from pathlib import Path

import numpy as np
from PIL import Image
from pypdf import PdfReader

SOURCE = "2b7e0ff13e9956073dd0085aa4b40a3db9ab75aa8cea3a8f2a3642dbd6a233dd"
# Zero-based native PDF image coordinates. Lanes identified by the printed
# times and gaps between bands after inspecting the complete page.
STRIPS = {
    "S2A": (
        1000,
        "/Image20",
        (752, 926),
        (358, 465),
        [48, 111, 174, 233, 293, 349, 405, 462, 520, 580],
    ),
    "S2C": (
        10,
        "/Image29",
        (733, 932),
        (356, 448),
        [28, 86, 143, 201, 260, 318, 375, 433, 496, 553],
    ),
}
HOURS = (0, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 16)
CENTRAL = (0, 16, 220)
SETTINGS = list(itertools.product((-4, 0, 4), (12, 16, 20), (200, 220, 235)))


def position(image, center, limits, setting):
    offset, radius, threshold = setting
    x = center + offset
    start, stop = limits
    region = image[start:stop, x - radius : x + radius]
    if region.shape != (stop - start, 2 * radius):
        raise ValueError("Lane box is outside the image")
    w = np.maximum(0, threshold - region.astype(float)).sum(axis=1)
    return np.arange(start, stop) @ w / w.sum(), np.mean(region == 0), np.mean(region <= 5)


def table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {k: f"{v:.8g}" if isinstance(v, (float, np.floating)) else v for k, v in r.items()}
            )


def main(source, out):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("This coordinate map needs the original Zhang supplementary figures")
    images = PdfReader(source).pages[1]["/Resources"]["/XObject"]
    path = Path(__file__).resolve().parents[2] / "data/zhang/measurements.csv"
    with path.open() as f:
        observed = {
            (int(r["dose_nM"]), float(r["time_h"])): float(r["fraction"])
            for r in csv.DictReader(f)
            if r["tRNA"] == "Asn" and r["panel"].startswith("S2")
        }
    lanes, pairs = [], []
    for panel, (dose, ref, size, limits, centers) in STRIPS.items():
        obj = images[ref]
        if obj["/Filter"] != "/DCTDecode":
            raise ValueError("Expected the original JPEG")
        with Image.open(io.BytesIO(obj.get_data())) as im:
            if im.size != size:
                raise ValueError("Unexpected image dimensions")
            # RGB channels in these grayscale panels describe the same intensity.
            image = np.asarray(im)[:, :, 0]
        previous = None
        for t, x in zip(HOURS, centers, strict=True):
            samples = np.array([position(image, x, limits, z) for z in SETTINGS])
            y, black, dark = samples[SETTINGS.index(CENTRAL)]
            center = samples[:, 0]
            value = observed[dose, t]
            info = dict(panel=panel, dose_nM=dose)
            lanes.append(
                dict(
                    **info,
                    time_h=t,
                    center_x=x,
                    first_y=limits[0],
                    exclusive_last_y=limits[1],
                    plotted_fraction=value,
                    center_y=y,
                    min_y=center.min(),
                    max_y=center.max(),
                    fraction_at_zero=black,
                    fraction_at_most_5=dark,
                )
            )
            if previous is not None:
                prev_time, prev_value, original = previous
                # Evaluate the same box and threshold choices in neighboring lanes.
                dif = original - center
                pairs.append(
                    dict(
                        **info,
                        start_h=prev_time,
                        end_h=t,
                        plotted_change=value - prev_value,
                        upward_px=dif[SETTINGS.index(CENTRAL)],
                        min_upward_px=dif.min(),
                        max_upward_px=dif.max(),
                        upward_choices=int(sum(dif > 0)),
                        settings=len(dif),
                    )
                )
            previous = t, value, center
    out.mkdir(parents=True, exist_ok=False)
    table(out / "lanes.csv", lanes)
    table(out / "shifts.csv", pairs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("out", type=Path)
    opts = p.parse_args()
    main(opts.pdf, opts.out)
