"""Reshape the HPA 25.1 normal human cell-type aggregates without imputing values.

See docs/human-work/expression.md for archive links and interpretation.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
from itertools import groupby
from pathlib import Path
from zipfile import ZipFile


OUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# SHA-256 of each downloaded ZIP at v25.proteinatlas.org/download/tsv/
HASHES = {
    "type": "2ddd3d90fb050a8efea508792ba7741c510fb5aa3d89f352aab99794ec2c9d64",
    "type_cell_types": "9cd6d471fca98188a659b4ee2f0bd22e107bf0ff9d1363839cd7787b57696c74",
    "datasets": "c37f6758c16aa3ab38fe16af479339ccf62c249f33e1e4a10bcb7df250f64bea",
    "clusters": "bd23b3f354774658ac0bd0fafd0699feefea29078e1549514fbe3707d5ee2ac9",
}


def hpa(folder, name):
    member = f"rna_single_cell_{name}.tsv"
    path = folder / (member + ".zip")
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES[name]:
        raise ValueError(f"Expected pinned HPA 25.1 archive for {name}")
    with ZipFile(path) as archive, archive.open(member) as raw:
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as text:
            rows = csv.reader(text, delimiter="\t")
            next(rows)
            yield from rows


def save(name, columns, rows):
    with (OUT / f"expression-{name}.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def matrix(folder, labels):
    label_set = set(labels)
    gene_index = {}
    with gzip.open(OUT / "genes.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
        for gene in csv.DictReader(stream, delimiter="\t"):
            key = gene["gene_stable_id"]
            if key in gene_index:
                raise ValueError(f"Ambiguous primary-assembly gene key {key}")
            gene_index[key] = (gene["gene_id"], gene["symbol"], gene["gene_type"])
    observed, zero = Counter(), Counter()
    seen = set()
    exceptions = []
    ids = "gene_stable_id hpa_symbol gene_id symbol gene_type"
    with (OUT / "expression.tsv.gz").open("wb") as raw, \
            gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped, \
            io.TextIOWrapper(zipped, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(ids.split() + ["n_reported", "n_reported_zero", "n_unreported"] + labels)
        for gene, records in groupby(hpa(folder, "type"), key=lambda r: r[0]):
            if gene in seen:
                raise ValueError(f"Noncontiguous records for {gene}")
            seen.add(gene)
            values = {}
            symbols = set()
            n_zero = 0
            for _, name, cell, value in records:
                if cell in values or cell not in label_set:
                    raise ValueError(f"Repeated or unknown HPA type for {gene}: {cell}")
                symbols.add(name)
                values[cell] = value
                observed[cell] += 1
                if value == "0.0":
                    zero[cell] += 1
                    n_zero += 1
            symbol, = symbols
            matched = gene_index.get(gene, ("", "", ""))
            identity = (gene, symbol, *matched)
            if not matched[0] or matched[1] != symbol:
                problem = "symbol_differs" if matched[0] else "no_gene_match"
                exceptions.append((*identity, problem))
            # Source decimals pass through verbatim. Only missing pairs become blanks.
            writer.writerow((*identity, len(values), n_zero, len(labels) - len(values),
                             *(values.get(label, "") for label in labels)))
    save("mapping", ids + " status", exceptions)
    return len(seen), observed, zero


def build(folder):
    types = list(hpa(folder, "type_cell_types"))
    labels = [row[0] for row in types]
    datasets = list(hpa(folder, "datasets"))
    clusters = list(hpa(folder, "clusters"))
    included = defaultdict(list)
    for row in clusters:
        if row[6] == "yes":
            included[row[2]].append(row)

    n_genes, observed, zero = matrix(folder, labels)
    summary = []
    for cell, group, cell_class in types:
        contributing = included[cell]
        tissues = sorted({row[0] for row in contributing})
        total = sum(int(row[5]) for row in contributing)
        summary.append((cell, group, cell_class, len(tissues), len(contributing), total,
                        observed[cell], zero[cell], n_genes - observed[cell], "|".join(tissues)))
    save("types", "cell_type cell_group cell_class n_datasets n_clusters cells_or_nuclei "
         "n_reported n_reported_zero n_unreported tissues", summary)
    save("datasets", "tissue technique data_source cells_or_nuclei total_reads pubmed_id", datasets)
    save("clusters", "tissue cluster cell_type detail cell_class cells_or_nuclei included "
         "annotation_reliability", clusters)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
