"""Static candidates for linking *whole-cell* estimates to the SC03 inventory.

Require an explicit stock assignment, a matching source symbol/accession
and a direct start entry. No fixture imports and no inference of occupancy
or protein abundance from a catalytic rate. Excludes dynamically generated
names, aliases, unspecified compartments and ambiguous exact matches.
"""
import ast
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
FOLDER = ROOT / "runs/contributions"
WORD = re.compile(r"[A-Za-z0-9][A-Za-z0-9-]*")


def assignment(node):
    if isinstance(node, ast.Assign) and len(node.targets) == 1:
        return node.targets[0], node.value
    if isinstance(node, ast.AnnAssign):
        return node.target, node.value
    return None, None


def declared():
    lookup = defaultdict(set)
    for row in (ROOT / "data/human_proteins.tsv").read_text().splitlines()[1:]:
        accession, symbols = row.split("\t")
        for gene in symbols.split(";"):
            gene = gene.strip()
            if not gene:
                continue
            for prefix in ("active_", "free_", ""):
                lookup[prefix + gene.lower().replace("-", "_")].add((accession, gene))
    for path in sorted(FOLDER.glob("*.py")):
        if path.name.startswith("_"):
            continue
        text = path.read_text()
        if ".stock(" not in text:
            continue
        syntax = ast.parse(text)
        words = set(WORD.findall(text))
        stocks, amounts = {}, {}
        for node in syntax.body:
            left, right = assignment(node)
            if not isinstance(left, ast.Name):
                continue
            if left.id == "start" and isinstance(right, ast.Dict):
                for key, value in zip(right.keys, right.values):
                    if isinstance(key, ast.Name):
                        amounts[key.id] = ast.unparse(value)
                continue
            if not (isinstance(right, ast.Call) and isinstance(right.func, ast.Attribute)
                    and right.func.attr == "stock" and len(right.args) >= 3):
                continue
            compartment, name = right.args[:2]
            if not isinstance(name, ast.Constant) or not isinstance(name.value, str):
                continue
            hits = [(acc, gene) for acc, gene in lookup.get(name.value, ())
                    if acc in words or gene in words]
            if len(hits) != 1:
                continue
            accession, gene = hits[0]
            stocks[left.id] = (accession, gene, name.value, ast.unparse(compartment),
                               path.stem, node.lineno)
        for name, stock in stocks.items():
            if name in amounts:
                yield (*stock, amounts[name])


def candidates():
    by_accession = defaultdict(list)
    for acc, *hit in declared():
        by_accession[acc].append(tuple(hit))
    return dict(by_accession)


if __name__ == "__main__":
    import csv
    import sys
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("accession", "gene", "stock", "compartment_expr", "module", "line", "start_expr"))
    writer.writerows(declared())
