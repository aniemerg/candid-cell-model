"""Refresh the five HeLa goals using only the saved run and docs/hela-goals.md.

    python3 scripts/hela_progress.py          # show the counts
    python3 scripts/hela_progress.py --write  # refresh the README and SVG
"""
import argparse
import csv
import gzip
from html import escape
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
PULSE = ROOT / "calibration/hela/unified/pulse"
AREAS = {
    "Genome and chromatin": "genes",
    "Transcriptional regulation": "genes",
    "Signal transduction": "routes",
    "Cell-cycle control": "steps",
    "Nuclear maintenance": "repair processes",
}


def counts():
    with gzip.open(PULSE / "cohorts.csv.gz", "rt", newline="") as stream:
        genes = {r["gene"] for r in csv.DictReader(stream) if r["accession"]}
    with gzip.open(PULSE / "trajectory.csv.gz", "rt", newline="") as stream:
        samples = list(csv.DictReader(stream))
    sections = {}
    for section in (DOCS / "hela-goals.md").read_text().split("\n## ")[1:]:
        name, _, body = section.partition("\n")
        sections[name] = body

    for area, unit in AREAS.items():
        tasks = re.findall(r"^- \[([ xX])\] (.+)$", sections[area], re.M)
        targets = set()
        for mark, task in tasks:
            if mark == " ":
                continue
            fields = re.findall(r"`([^`]+)`", task)
            if len(fields) < (2 if unit == "genes" else 1):
                raise ValueError(f"Missing target or readout in {task}")
            readout = fields[-1]
            if len({float(row[readout]) for row in samples}) < 2:
                raise ValueError(f"No change in saved readout {readout}")
            if unit == "genes":
                targets.update(fields[0].split())
            else:
                targets.add(task)
        if unit == "genes" and targets - genes:
            raise ValueError(f"{area} missing from saved cohorts: {sorted(targets - genes)}")
        total = len(genes) if unit == "genes" else len(tasks)
        if not total:
            raise ValueError(f"Missing denominator for {area}")
        yield area, unit, len(targets), total


def graphic(rows):
    width, pitch = 740, 62
    height = pitch * len(rows) - 12
    groups, descriptions = [], []
    for i, (area, unit, done, total) in enumerate(rows):
        ratio = done / total
        pct = f"{ratio:.1%}" if 0 < ratio < 1 else f"{ratio:.0%}"
        summary = f"{done:,} of {total:,} {unit}"
        descriptions.append(f"{area} · {summary} ({pct})")
        bars = []
        if unit == "genes":
            bars.append(f'<rect class="track" width="{width}" height="17" rx="5"/>')
            if done:
                bars.append(f'<rect class="fill" width="{width * ratio:.3f}" height="17" rx="1"/>')
        else:
            # One segment per named commitment in the roadmap.
            gap = 4
            step = (width + gap) / total
            for j in range(total):
                style = "fill" if j < done else "track"
                bars.append(f'<rect class="{style}" x="{j * step:.2f}" width="{step - gap:.2f}" height="17" rx="4"/>')
        groups.append(f"""  <g transform="translate(0 {pitch * i})">
    <text y="17">{escape(area)}</text>
    <text class="value" x="{width}" y="17" text-anchor="end">{summary}   ·   {pct}</text>
    <g transform="translate(0 27)">{''.join(bars)}</g>
  </g>""")
    alt = ". ".join(descriptions) + "."
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-label="{escape(alt)}">
  <style>
    text {{ font: 600 17px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; fill: #1f2328 }}
    .value {{ font-size: 16px; fill: #414c59 }}
    .track {{ fill: #e4e8ed }}
    .fill {{ fill: #087e78 }}
    @media (prefers-color-scheme: dark) {{
      text {{ fill: #e6edf3 }}
      .value {{ fill: #c9d1d9 }}
      .track {{ fill: #30363d }}
      .fill {{ fill: #45ccc0 }}
    }}
  </style>
{chr(10).join(groups)}
</svg>
"""
    return svg, alt


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    svg, alt = graphic(list(counts()))
    print(alt)
    if args.write:
        readme = ROOT / "README.md"
        image = f"![{alt}](docs/hela-progress.svg)"
        text, n = re.subn(r"^!\[.*?\]\(docs/hela-progress\.svg\)$",
                          lambda _: image, readme.read_text(), flags=re.M)
        if n != 1:
            raise SystemExit("Expected one HeLa progress image in README.md")
        (DOCS / "hela-progress.svg").write_text(svg)
        readme.write_text(text)


if __name__ == "__main__":
    main()
