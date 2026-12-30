"""Summarize protein coverage, metabolic network size and saved HeLa activity.

    uv run python scripts/protein_progress.py          # print the count
    uv run python scripts/protein_progress.py --write  # also update docs/progress.svg and README.md

Combine mapped Human-GEM protein accessions with those found in contributions.
A contribution identifies a protein when both conditions hold:

  * a stock is named for its gene, for example `active_glb1` for GLB1, and
  * the file's text gives the gene symbol in capitals, or the UniProt accession.

The second condition keeps `camp` (cyclic AMP) from counting as the gene CAMP. The count
says a protein has a place in the model. It says nothing about how well it is modeled.
It misses proteins held under another name, such as a complex, a family or an alias.
It can count a protein whose gene name also names something else in the same file.

The total is the list of reviewed human entries in UniProtKB 2026_04, in
data/human_proteins.tsv (UniProt, CC BY 4.0). It has about one entry per
protein-coding gene and does not count isoforms or modified forms.
"""
import argparse
import csv
import importlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src"), str(ROOT / "python-framework")]
FOLDER = ROOT / "runs/contributions"
GEM = ROOT / "calibration/hela/human_gem"
# Rounded sizes of Human1 and EHMN 2026. See docs/cell.md for sources.
REFERENCE_LOW, REFERENCE_HIGH = 13_000, 23_000
WORD = re.compile(r"[A-Za-z0-9][A-Za-z0-9-]*")


def plain(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


def proteins() -> dict[str, list[tuple[str, str]]]:
    """Accession and symbol of each reviewed protein, by the symbol as a stock would spell it."""
    found: dict[str, list[tuple[str, str]]] = {}
    for line in (ROOT / "data/human_proteins.tsv").read_text().splitlines()[1:]:
        accession, genes = line.split("\t")
        for gene in filter(None, (g.strip() for g in genes.split(";"))):
            found.setdefault(plain(gene), []).append((accession, gene))
    return found


def count() -> tuple[set[str], int, int, list[str]]:
    by_symbol = proteins()
    counted: set[str] = set()
    stocks: set[str] = set()
    failed: list[str] = []
    files = [p for p in sorted(FOLDER.glob("*.py")) if not p.name.startswith("_")]
    for file in files:
        try:
            module = importlib.import_module(f"runs.contributions.{file.stem}")
        except Exception:  # noqa: BLE001  a file that does not load is left out of the count
            failed.append(file.stem)
            continue
        words = set(WORD.findall(file.read_text()))
        for stock in module.start:
            stocks.add(stock.key)
            pieces = stock.key.split(".")[-1].split("_")
            # A hyphenated symbol such as NKX2-5 is spelled nkx2_5 in a stock name.
            for piece in {*pieces, *(a + b for a, b in zip(pieces, pieces[1:]))}:
                for accession, gene in by_symbol.get(piece, ()):
                    if gene in words or accession in words:
                        counted.add(accession)
    return counted, len(stocks), len(files), failed


def graphic(done: int, total: int, reactions: int, active: int) -> tuple[str, str]:
    """Use a comparison band for network size. Only known denominators get percentages."""
    width = 740
    band = round(width * REFERENCE_LOW / REFERENCE_HIGH)
    reference = f"≈{REFERENCE_LOW // 1000}k–{REFERENCE_HIGH // 1000}k"
    alt = (
        f"Protein coverage {done:,} of {total:,} ({done / total:.1%}). "
        f"Human-GEM contains {reactions:,} reactions. Other human networks span "
        f"roughly {REFERENCE_LOW:,}–{REFERENCE_HIGH:,} entries. "
        f"The HeLa simulations used {active:,} of {reactions:,} ({active / reactions:.1%})."
    )

    def row(y, label, value, ratio, style):
        return f"""  <g transform="translate(0 {y})">
    <text y="17">{label}</text>
    <text x="{width}" y="17" text-anchor="end">{value}</text>
    <rect class="track" y="28" width="{width}" height="20" rx="6"/>
    <rect class="{style}" y="28" width="{round(width * ratio)}" height="20" rx="6"/>
  </g>"""

    proteins = row(0, "Human proteins represented", f"{done:,} of {total:,}   ·   {done / total:.1%}",
                   done / total, "protein")
    network = row(70, "Human-GEM network size", f"{reactions:,} reactions",
                  reactions / REFERENCE_HIGH, "network")
    activity = row(140, "Active reactions in the HeLa simulations",
                   f"{active:,} of {reactions:,}   ·   {active / reactions:.1%}",
                   active / reactions, "active")
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 192" width="{width}" height="192" role="img" aria-label="{alt}">
  <style>
    text {{ font: 600 16px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; fill: #1f2328 }}
    .track {{ fill: #e4e8ed }}
    .protein {{ fill: #1f883d }}
    .network {{ fill: #0969da }}
    .active {{ fill: #8250df }}
    .band {{ fill: #d2e8ff }}
    .note {{ font-size: 13px; fill: #053c7c }}
    @media (prefers-color-scheme: dark) {{
      text {{ fill: #e6edf3 }}
      .track {{ fill: #30363d }}
      .protein {{ fill: #3fb950 }}
      .network {{ fill: #58a6ff }}
      .active {{ fill: #bc8cff }}
      .band {{ fill: #153a60 }}
      .note {{ fill: #c6e5ff }}
    }}
  </style>
{proteins}
{network}
  <rect class="band" x="{band}" y="98" width="{width - band}" height="20" rx="6"/>
  <text class="note" x="{(band + width) // 2}" y="113" text-anchor="middle">Published models {reference}</text>
{activity}
</svg>
"""
    return svg, alt


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--write", action="store_true", help="update docs/progress.svg and README.md")
    write = parser.parse_args().write
    counted, stocks, files, failed = count()
    with (ROOT / "data/human_proteins.tsv").open(newline="") as stream:
        reviewed = {r["accession"] for r in csv.DictReader(stream, delimiter="\t")}
    with (GEM / "genome_data/genes/stocks.csv").open(newline="") as stream:
        mapped = {r["accession"] for r in csv.DictReader(stream)} & reviewed
    coverage = json.loads((GEM / "results/matched/full_coverage.json").read_text())
    svg, alt = graphic(len(counted | mapped), len(reviewed), coverage["reactions"], coverage["union_active"])
    print(alt)
    print(f"{len(counted):,} from contributions, {len(mapped - counted):,} additional Human-GEM matches")
    print(f"{stocks:,} amounts, {files:,} files, {len(failed)} not loaded")
    if write:
        readme = ROOT / "README.md"
        line = (
            f"![{alt}](docs/progress.svg)\n\n"
            f"**{files:,}** contribution files · **{stocks:,}** tracked amounts · "
            f"**{len(mapped - counted):,}** additional proteins from Human-GEM"
        )
        if failed:
            line += f"\n\nPartial count. {len(failed):,} contribution files could not be loaded."
        text, n = re.subn(r"(<!-- progress -->\n).*?(<!-- /progress -->)",
                          lambda m: m[1] + line + "\n" + m[2], readme.read_text(), flags=re.S)
        if n != 1:
            raise SystemExit("README.md has no progress markers")
        (ROOT / "docs/progress.svg").write_text(svg)
        readme.write_text(text)


if __name__ == "__main__":
    main()
