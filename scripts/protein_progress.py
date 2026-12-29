"""Count the human proteins the cell model gives an amount to, and redraw the README's bar.

    uv run python scripts/protein_progress.py          # print the count
    uv run python scripts/protein_progress.py --write  # also update docs/progress.svg and README.md

A protein counts when two things hold in the same contribution file:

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
import importlib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src"), str(ROOT / "python-framework")]
FOLDER = ROOT / "runs/contributions"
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


def bar(done: int, total: int) -> str:
    share = done / total
    width = 720
    filled = round(width * share)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 64" width="{width}" height="64" role="img" aria-label="{done:,} of {total:,} human proteins, {share:.0%}">
  <style>
    text {{ font: 600 15px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; fill: #1f2328 }}
    .rest {{ fill: #d7dce1 }}
    .done {{ fill: #1f883d }}
    @media (prefers-color-scheme: dark) {{ text {{ fill: #e6edf3 }} .rest {{ fill: #3a424c }} .done {{ fill: #3fb950 }} }}
  </style>
  <text x="0" y="18">{done:,} of {total:,} human proteins have a place in the model</text>
  <text x="{width}" y="18" text-anchor="end">{share:.0%}</text>
  <clipPath id="round"><rect y="32" width="{width}" height="22" rx="11"/></clipPath>
  <g clip-path="url(#round)">
    <rect class="rest" y="32" width="{width}" height="22"/>
    <rect class="done" y="32" width="{filled}" height="22"/>
  </g>
</svg>
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--write", action="store_true", help="update docs/progress.svg and README.md")
    write = parser.parse_args().write
    counted, stocks, files, failed = count()
    total = len((ROOT / "data/human_proteins.tsv").read_text().splitlines()) - 1
    print(f"{len(counted):,} of {total:,} proteins, {stocks:,} amounts, {files:,} files, {len(failed)} not loaded")
    if write:
        (ROOT / "docs/progress.svg").write_text(bar(len(counted), total))
        readme = ROOT / "README.md"
        line = (
            f"![{len(counted):,} of {total:,} human proteins have a place in the model]"
            f"(docs/progress.svg)\n\n"
            f"**{files:,}** contribution files · **{stocks:,}** tracked amounts"
        )
        text, n = re.subn(r"(<!-- progress -->\n).*?(<!-- /progress -->)",
                          lambda m: m[1] + line + "\n" + m[2], readme.read_text(), flags=re.S)
        if n != 1:
            raise SystemExit("README.md has no progress markers")
        readme.write_text(text)


if __name__ == "__main__":
    main()
