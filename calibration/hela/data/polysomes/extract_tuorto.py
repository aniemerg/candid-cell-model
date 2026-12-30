"""Digitize Figure 4C and the SF-family Figure 4D series from the article PDF.

Requires Poppler pdftocairo. The source is a vector plot, so the extraction
uses path geometry rather than estimating heights from a screen image.
"""
import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
URL = "https://rcastoragev2.blob.core.windows.net/ddbedbf497b8e91cd9774916c92f5d15/PMC6138434.pdf"
SHA256 = "7ee3a55e7a41d1620f9d2d059f99b751e3ac19f9ad7200a692ba4b9eecfeaacb"
COLORS = {
    "S": "rgb(43.136597%, 65.881348%, 85.881042%)",
    "SF": "rgb(90.979004%, 22.744751%, 29.411316%)",
    "SF+q": "rgb(97.254944%, 76.470947%, 78.038025%)",
}
LINE_COLORS = {
    "SF": "rgb(89.411926%, 12.940979%, 3.921509%)",
    "SF+q": "rgb(91.764832%, 57.646179%, 74.508667%)",
    "SF+qR": "rgb(94.509888%, 79.214478%, 88.233948%)",
}


def numbers(d):
    return list(map(float, re.findall(r"-?\d+(?:\.\d+)?", d)))


def bounds(d):
    n = numbers(d)
    return min(n[::2]), max(n[::2]), min(n[1::2]), max(n[1::2])


def write_csv(name, rows):
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def bars(paths):
    # Centers and the axis endpoints are in page-5 PDF points. These anchors
    # come from the vector axis and bar boundaries in the published figure.
    y0, y60 = 148.878906, 94.964844
    scale = (y0 - y60) / 60
    result = []
    for name, cx in (("S", 365.9336), ("SF", 374.0645), ("SF+q", 382.2598)):
        rects = []
        for color, d in paths:
            if color != COLORS[name] or " Z " not in d or len(d) > 160:
                continue
            x0, x1, top, bottom = bounds(d)
            if abs((x0 + x1) / 2 - cx) < 0.3 and 2 < x1 - x0 < 4 and bottom > 145:
                rects.append((top, bottom))
        if not rects:
            raise ValueError(f"No bar for {name}")
        top = min(t for t, b in rects)
        caps = []
        for color, d in paths:
            if color != "rgb(0%, 0%, 0%)" or len(d) > 120 or " L " not in d:
                continue
            n = numbers(d)
            if len(n) < 8:
                continue
            x0, x1, ymin, ymax = bounds(d)
            if abs(n[0] - cx) < 0.4 and abs(n[1] - top) < 0.6 and 0.5 < top - ymin < 6:
                caps.append(ymin)
        if len(caps) != 1:
            raise ValueError(f"Ambiguous cap for {name}: {caps}")
        value, cap = (y0 - top) / scale, (y0 - caps[0]) / scale
        result.append(dict(condition=name, mean_percent=round(value, 2),
                           upper_cap_percent=round(cap, 2),
                           upper_extent_percentage_points=round(cap - value, 2),
                           n=5, dispersion="unspecified_in_4C_caption"))
    return result


def segment_nodes(d):
    nodes = []
    for sub in re.findall(r"M[^M]+", d):
        commands = re.findall(r"([MLC])([^MLCZ]*)", sub)
        v = [numbers(arg) for op, arg in commands]
        if [op for op, arg in commands] != ["M", "L", "C", "C", "L", "C", "C"]:
            raise ValueError("Unexpected line segment geometry")
        a, b, c, z = v[0][:2], v[1][:2], v[3][-2:], v[4][:2]
        start = tuple((x + y) / 2 for x, y in zip(a, z))
        end = tuple((x + y) / 2 for x, y in zip(b, c))
        if not nodes:
            nodes.append(start)
        else:
            # Adjacent line segments share their endpoint.
            nodes[-1] = tuple((x + y) / 2 for x, y in zip(nodes[-1], start))
        nodes.append(end)
    # The first segment is the horizontal extension ending at passage zero.
    return nodes[1:]


def polygon_centroid(d):
    n = numbers(d)
    points = list(zip(n[::2], n[1::2]))
    if len(points) < 3:
        return None
    area = xsum = ysum = 0.0
    for (x, y), (u, v) in zip(points, points[1:] + points[:1]):
        cross = x * v - u * y
        area += cross
        xsum += (x + u) * cross
        ysum += (y + v) * cross
    if abs(area) < 1e-8:
        return None
    return (xsum / (3 * area), ysum / (3 * area), abs(area) / 2)


def partial_rescue(paths, reference):
    # The pale rescue line is overprinted at early passages. Fit its visible
    # polygon fragments within each segment; leave fully obscured nodes blank.
    intervals = [[] for _ in range(len(reference) - 1)]
    for color, d in paths:
        if color != LINE_COLORS["SF+qR"]:
            continue
        cent = polygon_centroid(d)
        if not cent:
            continue
        x0, x1, _, _ = bounds(d)
        x, y, area = cent
        if x1 - x0 < 1 or area < 0.2:
            continue
        for i, ((left, _), (right, _)) in enumerate(zip(reference, reference[1:])):
            if left <= x <= right:
                intervals[i].append((d, x, y, area))
                break
    estimates = [[] for _ in reference]
    for i, fragments in enumerate(intervals):
        if not fragments:
            continue
        # Fit all vertices of long visible fragments in this interval.
        pts = []
        for d, x, y, area in fragments:
            n = numbers(d)
            pts.extend(zip(n[::2], n[1::2]))
        if len(pts) < 3:
            continue
        mx, my = mean(x for x, y in pts), mean(y for x, y in pts)
        var = sum((x - mx) ** 2 for x, y in pts)
        if not var:
            continue
        slope = sum((x - mx) * (y - my) for x, y in pts) / var
        for j in (i, i + 1):
            x = reference[j][0]
            estimates[j].append(my + slope * (x - mx))
    out = [mean(v) if v else None for v in estimates]
    out[0] = 196.015625  # Shared zero at passage zero.
    return out


def growth(paths):
    lines = {}
    for name in ("SF", "SF+q"):
        matches = [d for color, d in paths if color == LINE_COLORS[name] and len(d) > 4000]
        if len(matches) != 1:
            raise ValueError(f"Ambiguous line for {name}")
        lines[name] = segment_nodes(matches[0])
    if any(len(nodes) != 14 for nodes in lines.values()):
        raise ValueError("Expected passages 0 through 13")
    rescue = partial_rescue(paths, lines["SF"])
    y0, y40 = 196.015625, 86.070312
    scale = (y0 - y40) / 40
    result = []
    for name in ("SF", "SF+q", "SF+qR"):
        ys = rescue if name == "SF+qR" else [y for x, y in lines[name]]
        for passage, y in enumerate(ys):
            result.append(dict(condition=name, passage=passage,
                population_doublings="" if y is None else round((y0 - y) / scale, 1),
                extraction=("obscured" if y is None else
                            "visible_fragment_fit" if name == "SF+qR" and passage else
                            "vector_centerline"),
                n=3, dispersion="SD_in_caption_not_digitized"))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if not a.pdf and not a.fetch:
        p.error("Supply --pdf or --fetch")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pdf = a.pdf or tmp / "article.pdf"
        if a.fetch and not a.pdf:
            subprocess.run(["curl", "-fsSL", "--max-time", "180", URL, "-o", str(pdf)], check=True)
        if hashlib.sha256(pdf.read_bytes()).hexdigest() != SHA256:
            raise ValueError("PDF differs from the source used for digitization")
        svg = tmp / "page.svg"
        subprocess.run(["pdftocairo", "-f", "5", "-l", "5", "-svg", str(pdf), str(svg)], check=True)
        paths = [(e.get("fill"), e.get("d")) for e in ET.parse(svg).iter()
                 if e.get("d") and e.get("fill")]
        write_csv("figure4c.csv", bars(paths))
        write_csv("figure4d.csv", growth(paths))


if __name__ == "__main__":
    main()
