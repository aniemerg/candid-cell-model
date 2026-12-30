"""Zhang et al. RNA, doi:10.1261/rna.075556.120, HeLa Fig S2 and S3.

Reuses the first pilot's axis and geometry checks. Run with a local copy
of supp_075556.120_Supplemental_Figures.pdf as the only argument.
"""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re
import subprocess

import numpy as np
from pypdf import PdfReader

OUT = Path(__file__).resolve().parents[1] / "data/zhang"
DIGEST = "2b7e0ff13e9956073dd0085aa4b40a3db9ab75aa8cea3a8f2a3642dbd6a233dd"
TIMES = np.array([0, .5, 1, 1.5, 2, 3, 4, 6, 8, 16])
PANELS = {"S2B": (1000, "/Meta22", "/Meta23"), "S2D": (10, "/Meta31", "/Meta32"),
          "S3B": (1000, "/Meta37", "/Meta38"), "S3D": (10, "/Meta41", "/Meta42")}
COLORS = {"square": "0.318 G", "circle": "0.945 0.251 0.251 RG",
          "up": "0.102 0.435 0.875 RG", "down": "0.216 0.678 0.42 RG"}
READOUTS = {
    "S2": [("His", "Q", "APB"), ("Asn", "Q", "APB"),
           ("Tyr", "Q+galQ", "acid"), ("Asp", "Q+manQ", "acid")],
    "S3": [("Tyr", "Q", "APB"), ("Tyr", "galQ", "derived"),
           ("Asp", "Q", "APB"), ("Asp", "manQ", "derived")],
}
DIGIT = .0005


def panel(source, name):
    if hashlib.sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Different supplement. Inspect paths and axes before extracting.")
    page = PdfReader(source).pages[int(name[1]) - 1]
    _, outer, inner = PANELS[name]
    a = page["/Resources"]["/XObject"][outer]
    b = a["/Resources"]["/XObject"][inner]
    data = b.get_data().decode("latin1").replace("\r", "")

    def matrix(v):
        sx, rx, ry, sy, dx, dy = map(float, v)
        if rx or ry:
            raise ValueError("Unexpected rotation")
        return np.array([[sx, 0, dx], [0, sy, dy], [0, 0, 1]])

    def placement(content, form):
        pattern = r"([0-9. ]+) cm\s+" + form + r" Do"
        return matrix(re.search(pattern, content.decode("latin1")).group(1).split())

    transform = (placement(page.get_contents().get_data(), outer) @ matrix(a["/Matrix"])
                 @ placement(a.get_data(), inner) @ matrix(b["/Matrix"]))

    # Major ticks extend ~52 local units, minor ticks ~26. Use ALL major ticks.
    tick = r"([\d.]+) ([\d.]+) m\n([\d.]+) ([\d.]+) l\nS"
    x, y, x2, y2 = np.array(re.findall(tick, data), float).T
    xt = np.sort(x[(x == x2) & (y-y2 > 50) & (y-y2 < 54)])
    yt = np.sort(y[(y == y2) & (x-x2 > 50) & (x-x2 < 54)])
    if (len(xt), len(yt)) != (4, 6):
        raise ValueError("Check S2 tick marks")
    ax = np.polyfit(xt, [0, 5, 10, 15], 1)
    ay = np.polyfit(yt, np.arange(6) / 5, 1)
    tick_error = abs(np.polyval(ay, yt)-np.arange(6)/5).max()
    return data, ax, ay, tick_error, transform


def extract(source, name, species):
    data, ax, ay, tick_error, _ = panel(source, name)
    # First colored stroke is the connector through the data, before its legend.
    # Its vertices survive even when one pigment obscures another at t = 0.
    colors = ({"square": "", "circle": "1 0 0 RG", "up": "0 0 1 RG", "down": "0 0.576 0 RG"}
              if name == "S3D" else COLORS)
    path = data.split("3 w\n" + colors[species] + "\n", 1)[1].split("\nS\n", 1)[0]
    x, y = np.array(re.findall(r"([\d.]+) ([\d.]+) [ml]", path), float).T
    # Independent path geometry check. B* fills the square, circle or triangle.
    markers = data.split(path, 1)[1].split("\nq\n", 1)[0].split("B*")[:-1]
    centers = []
    for mark in markers:
        if species == "square":
            a, b, w, h = map(float, re.findall(r"([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) re", mark)[0])
            centers.append((a+w/2, b+h/2))
        elif species == "circle":
            points = np.array(re.findall(r"([\d.]+) ([\d.]+) [mc]", mark), float)
            centers.append((points.min(0) + points.max(0))/2)
        else:
            triangle = np.array(re.findall(r"([\d.]+) ([\d.]+) [ml]", mark), float)
            centers.append(triangle[:3].mean(0))
    dx, dy = np.abs(np.array(centers).T - [x, y])
    times = np.polyval(ax, x)
    fractions = np.polyval(ay, y)
    if len(x) != len(TIMES) or len(centers) != len(x) or max(abs(times-TIMES)) > .005:
        raise ValueError("Mismatch between lane times and PDF coordinates")
    if max(dx) > 1 or max(dy)*ay[0]+tick_error+.15/2549 > DIGIT:
        raise ValueError("Symbol vs connector or tick discrepancy")
    if min(fractions) < -DIGIT or max(fractions) > 1 + DIGIT:
        raise ValueError("Fraction outside physical range beyond extraction tolerance")
    trna, form, assay = READOUTS[name[:2]][list(COLORS).index(species)]
    for t, tx, f, u, v, delta in zip(TIMES, times, fractions, x, y, dy):
        # A symbol centered on the zero tick can map to -0.000046 after
        # regression over all ticks. Preserve the raw value independently.
        role = "derived" if assay == "derived" else "initial" if t == 0 else "development"
        yield dict(cell_line="HeLa", dose_nM=PANELS[name][0], time_h=f"{t:g}",
                   tRNA=trna, form=form, fraction=f"{np.clip(f, 0, 1):.6f}", panel=name,
                   assay=assay, role=role, symbol=species, extraction_abs=DIGIT,
                   raw_fraction=f"{f:.8f}", vector_x=u, vector_y=v,
                   vector_time_h=f"{tx:.6f}", symbol_delta_f=f"{delta*ay[0]:.7f}",
                   axis_max_delta_f=f"{tick_error:.7f}", doi="10.1261/rna.075556.120")


def overlay(source, rows, out):
    """Project exported coordinates back onto a separate Poppler rendering."""
    from PIL import Image
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon

    boxes = {"S2B": (251, 36, 419, 172), "S2D": (253, 180, 425, 321),
             "S3B": (49, 254, 235, 400), "S3D": (327, 255, 515, 402)}
    dpi = 350
    scale = dpi / 72
    pages = {}
    for pg in ("2", "3"):
        data = subprocess.check_output(["pdftoppm", "-f", pg, "-l", pg, "-singlefile",
                                        "-r", str(dpi), "-png", str(source)])
        pages[pg] = Image.open(io.BytesIO(data))
    fig, axes = plt.subplots(2, 2, figsize=(11, 10.5))
    fig.subplots_adjust(.025, .072, .98, .899, wspace=.055, hspace=.14)
    for ax, name in zip(axes.flat, PANELS):
        _, px, py, _, m = panel(source, name)
        box = boxes[name]
        x0, y0, x1, y1 = box
        crop = pages[name[1]].crop(tuple(scale*v for v in box))
        view = ax.imshow(crop, extent=(x0, x1, y1, y0))
        if name.startswith("S2"):
            # Avoid the neighboring panel letter in the lower left margin.
            outline = [(x0,y0),(x1,y0),(x1,y1),(276,y1),(276,y1-12),(x0,y1-12)]
            view.set_clip_path(Polygon(outline, transform=ax.transData))
        for r in rows:
            if r["panel"] != name:
                continue
            x = (float(r["time_h"])-px[1])/px[0]
            y = (float(r["fraction"])-py[1])/py[0]
            xp, yp, _ = m @ [x, y, 1]
            for width, c in [(2.2, "#112432"), (1.05, "#f9e767")]:
                ax.plot(xp, 540-yp, "+", ms=7, markeredgewidth=width, color=c)
        title = "Total modified" if name[1] == "2" else "Q and glycosylated Q"
        ax.set_title(f"{name}   ·   {title}", fontsize=11, weight="bold", color="#162d40", pad=2)
        ax.set_axis_off()
    fig.suptitle("HeLa   /   Four tRNAs across two doses", y=.969,
                 fontsize=17, weight="bold", color="#122438")
    fig.text(.5, .929, "Yellow crosses show values from the CSV. The source includes overlapping symbols.",
             ha="center", fontsize=10.5, color="#314b62")
    fig.text(.5, .044, "Zhang et al., RNA (2020)   ·   doi:10.1261/rna.075556.120   ·   CC BY-NC 4.0",
             ha="center", fontsize=9)
    fig.text(.5, .024, "Cropped panels with recovered coordinates added. Only the Q intermediates in S3 contribute additional measurements.",
             ha="center", fontsize=9)
    fig.savefig(out / "overlay.png", dpi=155)
    plt.close(fig)


def save(path, rows):
    with path.open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def paired(rows):
    pairs = {}
    for r in rows:
        if r["tRNA"] not in ("Asp", "Tyr"):
            continue
        key = r["dose_nM"], r["time_h"], r["tRNA"]
        pairs.setdefault(key, {})[r["assay"]] = float(r["fraction"])
    for (dose, t, species), v in pairs.items():
        difference = v["acid"] - v["APB"]
        violation = max(-difference, 0.)
        yield dict(dose_nM=dose, time_h=t, tRNA=species, acid_total=v["acid"], APB_Q=v["APB"],
                   derived_glyco_plotted=v["derived"], acid_minus_APB=f"{difference:.6f}",
                   discrepancy_vs_truncated_difference=f'{v["derived"] - max(0.,difference):.6f}',
                   min_joint_abs_error=f"{violation:.6f}", min_max_error=f"{violation/2:.6f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = [r for name in PANELS for symbol in COLORS for r in extract(args.source, name, symbol)]
    save(args.out / "measurements.csv", rows)
    with (args.out / "measurements.csv").open() as f:
        exported = list(csv.DictReader(f))
    save(args.out / "paired_gels.csv", list(paired(exported)))
    overlay(args.source, exported, args.out)


if __name__ == "__main__":
    main()
