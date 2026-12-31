"""Find contributor source references for reviewed human proteins.

Read only Git blobs from a published snapshot. No contribution or model import.
See docs/human-work/owners.md for the scope of the search and how to use it.
"""

import argparse
import ast
from collections import defaultdict
from contextlib import contextmanager
import csv
import gzip
import io
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs/human-work"
SNAPSHOT = "350f0b5c8a7219ca4ab31ee8848848b6e2409981"
CONTRIBUTIONS = "runs/contributions/"
GEM = "calibration/hela/human_gem/genome_data/genes/"
TOKENS = re.compile(r"[A-Za-z0-9_]+(?:[-/][A-Za-z0-9_]+)*")
# Only literal symbol arguments are considered. Check the called helper for
# the difference between declaring new material and reusing an existing amount.
HELPERS = {
    "partner", "homomer", "er_glycosylation", "oxidation", "replace_supply",
    "nascent_acetylation", "measured_lifetime", "supply", "translated_product",
    "assemble_supply", "matrix_delivery",
}
CLUES = ("stock_and_text", "helper", "accession_text", "symbol_text", "stock_name", "filename")


def join(values):
    return "|".join(sorted(set(values)))


def read_table(repo, path):
    data = subprocess.check_output(["git", "show", f"{SNAPSHOT}:{path}"], cwd=repo)
    if path.endswith(".gz"):
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode()), delimiter="," if path.endswith(".csv") else "\t")


def sources(repo):
    """Batch-read committed blobs, including the set-aside files."""
    tree = subprocess.check_output(
        ["git", "ls-tree", "-r", SNAPSHOT, CONTRIBUTIONS], cwd=repo
    )
    with subprocess.Popen(["git", "cat-file", "--batch"], cwd=repo,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as git:
        for row in tree.splitlines():
            meta, path = row.split(b"\t", 1)
            path = path.decode()
            if not path.endswith(".py") or path.endswith("/__init__.py"):
                continue
            git.stdin.write(meta.split()[-1] + b"\n")
            git.stdin.flush()
            _, kind, size = git.stdout.readline().split()
            data = git.stdout.read(int(size))
            if kind != b"blob" or git.stdout.read(1) != b"\n":
                raise ValueError(f"Unexpected Git object at {path}")
            yield path, data.decode()
        git.stdin.close()
        if git.wait():
            raise RuntimeError("Failed to read source snapshot")


@contextmanager
def table(suffix, columns):
    path = OUTPUT / f"owners{suffix}.tsv.gz"
    with path.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        yield writer


def identities(repo):
    uniprot, hgnc = {}, defaultdict(set)
    for row in read_table(repo, "docs/human-work/proteins.tsv.gz"):
        uniprot[row["accession"]] = {g.strip() for g in row["symbol"].split(";") if g.strip()}
    for row in read_table(repo, "docs/human-work/hgnc.tsv.gz"):
        if row["status"] == "Approved":
            for acc in row["uniprot_ids"].split("|"):
                if acc in uniprot:
                    hgnc[acc].add(row["symbol"])
    symbols, keys = defaultdict(set), defaultdict(set)
    for acc, genes in uniprot.items():
        for gene in genes | hgnc[acc]:
            symbols[gene].add(acc)
            for replacement in ("_", ""):
                keys[re.sub("[^a-z0-9]", replacement, gene.lower())].add(gene)
    return uniprot, hgnc, symbols, keys


def mentions(text, proteins, symbols):
    """First exact case-sensitive occurrence per token, including comments."""
    found = {}
    for line, value in enumerate(text.splitlines(), 1):
        for token in TOKENS.findall(value):
            # Preserve a whole punctuated symbol before considering a pair
            # such as two factors separated by a slash.
            words = [token] if token in symbols or token in proteins else re.split("[-/]", token)
            for word in words:
                if word in proteins or word in symbols:
                    found.setdefault(word, line)
    return found


def key_symbols(key, keys, width):
    pieces = key.lower().split("_")
    for i in range(len(pieces)):
        for n in range(1, min(width, len(pieces) - i) + 1):
            yield from keys.get("_".join(pieces[i:i+n]), ())


def stock_expression(node):
    """Show fixed parts of a stock expression. Never evaluate a Python call."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        return "".join(stock_expression(part) for part in node.values)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        return stock_expression(node.left) + stock_expression(node.right)
    return "?"


def stock_keys(node, parents):
    if not isinstance(node, ast.Name):
        key = stock_expression(node)
        if key != "?":
            yield key, node.lineno
        return
    # e.g. tuple(cell.stock(place, name, U) for name in ("a", "b")).
    outer = parents.get(node)
    while outer:
        if isinstance(outer, (ast.GeneratorExp, ast.ListComp, ast.SetComp, ast.DictComp)):
            for loop in outer.generators:
                if not isinstance(loop.target, ast.Name) or loop.target.id != node.id:
                    continue
                if isinstance(loop.iter, (ast.Tuple, ast.List)):
                    for item in loop.iter.elts:
                        if isinstance(item, ast.Constant) and isinstance(item.value, str):
                            yield item.value, item.lineno
                return
        outer = parents.get(outer)


def signals(path, text, imports):
    tree = ast.parse(text, filename=path)
    parents = {child: parent for parent in ast.walk(tree) for child in ast.iter_child_nodes(parent)}
    for call in ast.walk(tree):
        if isinstance(call, ast.ImportFrom) and (call.module or "").startswith("runs.contributions."):
            source = call.module.replace(".", "/") + ".py"
            names = [name.name + (" as " + name.asname if name.asname else "") for name in call.names]
            imports.writerow((path, call.lineno, source, join(names)))
        if not isinstance(call, ast.Call) or not call.args:
            continue
        name = getattr(call.func, "attr", None) or getattr(call.func, "id", None)
        if name in {"stock", "golgi_stock"}:
            key = call.args[0 if len(call.args) == 1 else 1]
            for label, line in stock_keys(key, parents):
                yield "stock", label, line, name
        elif name in HELPERS:
            for position, arg in enumerate(call.args, 1):
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                    yield "helper", arg.value, arg.lineno, f"{name}[{position}]"


def file_links(path, text, identities, width, imports):
    proteins, _, symbols, keys = identities
    words = mentions(text, proteins, symbols)
    clues = defaultdict(lambda: defaultdict(set))
    for token, line in words.items():
        if token in proteins:
            clues[token]["accession_text"].add(line)
        for acc in symbols.get(token, ()):
            clues[acc]["symbol_text"].add((line, token))
    for kind, label, line, call in signals(path, text, imports):
        matched = key_symbols(label, keys, width) if kind == "stock" else [label]
        for gene in matched:
            for acc in symbols.get(gene, ()):
                tag = kind
                if kind == "stock":
                    tag = "stock_and_text" if acc in words or gene in words else "stock_name"
                clues[acc][tag].add((line, gene, call, label))
    for gene in key_symbols(Path(path).stem, keys, width):
        for acc in symbols[gene]:
            clues[acc]["filename"].add(gene)
    for acc, hits in sorted(clues.items()):
        # Keep all signals, even where the same file names several possible products.
        first = next(k for k in CLUES if hits.get(k))
        stocks = hits["stock_and_text"] | hits["stock_name"]
        candidates = {gene for _, gene in hits["symbol_text"]} | hits["filename"]
        candidates.update(g for _, g, _, _ in stocks | hits["helper"])
        others = {other for g in candidates for other in symbols[g]} - {acc}
        line = ""
        if first == "accession_text":
            line = min(hits[first])
        elif first != "filename":
            line = min(hits[first])[0]
        yield (
            acc, path, "set_aside" if Path(path).name.startswith("_") else "contribution",
            first, line, join(others), min(hits["accession_text"], default=""),
            join(f"{g}@{n}" for n, g in hits["symbol_text"]),
            join(f"{g}={f}({s})@{n}" for n, g, f, s in stocks),
            join(f"{f}={g}@{n}" for n, g, f, _ in hits["helper"]), join(hits["filename"]),
        )


def gem_links(repo, proteins):
    """Keep the upstream ID and the separate frozen-pool assignment distinct."""
    stocks = {}
    for n, row in enumerate(read_table(repo, GEM + "stocks.csv"), 2):
        stocks[row["ensembl"], row["accession"]] = n
    for n, row in enumerate(read_table(repo, GEM + "mapping.csv"), 2):
        upstream = set(row["upstream_uniprot"].split(";"))
        assigned = row["accession"]
        for acc in sorted((upstream | {assigned}) & proteins.keys()):
            yield (
                acc, row["ensembl"], row["symbol"], int(acc in upstream), row["match"],
                int(acc == assigned), row["upstream_uniprot"], row["competing_ensembl"],
                n, stocks.get((row["ensembl"], acc), ""),
            )


def build(repo):
    OUTPUT.mkdir(parents=True, exist_ok=True)
    ids = identities(repo)
    proteins, hgnc, symbols, keys = ids
    width = max(k.count("_") + 1 for k in keys)
    locations = defaultdict(lambda: defaultdict(list))
    with (
        table("-files", ("accession", "path", "file_kind", "clue", "line", "other_accessions",
                         "accession_line", "symbol_lines", "stocks", "helpers", "filename_symbols")) as files,
        table("-imports", ("path", "line", "from_path", "names")) as imports,
    ):
        for path, text in sources(repo):
            for link in file_links(path, text, ids, width, imports):
                files.writerow(link)
                acc, _, kind, clue, line = link[:5]
                name = Path(path).name + (f":{line}" if line else "")
                locations[acc][kind if kind == "set_aside" else clue].append(name)

    with table("-gem", ("accession", "ensembl", "symbol", "in_upstream", "match", "assigned",
                       "upstream_accessions", "competing_ensembl", "mapping_line", "stock_line")) as gem:
        for link in gem_links(repo, proteins):
            gem.writerow(link)
            locations[link[0]]["gem"].append(link[1])

    groups = (*CLUES, "set_aside", "gem")
    with table("", ("accession", "symbol", "hgnc_symbols", "other_accessions", "lookup", *groups)) as index:
        for acc, genes in sorted(proteins.items()):
            related = {other for g in genes | hgnc[acc] for other in symbols[g]} - {acc}
            where = locations[acc]
            lookup = "references" if where else "unresolved"
            index.writerow((acc, join(genes), join(hgnc[acc]), join(related), lookup,
                            *(join(where[group]) for group in groups)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repository", type=Path, default=ROOT,
                     help="Local Git checkout containing the pinned public commit")
    build(cli.parse_args().repository.resolve())
