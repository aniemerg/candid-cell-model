"""Index normal human tissue protein profiles and HPA reliability labels.

Only aggregate IHC annotations are used. See docs/human-work/protein-context.md.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1] / "docs/human-work"
# SHA-256 for HPA 25.1 ZIP files from https://v25.proteinatlas.org/download/tsv/
PINS = {
    "data": "fa2315e5a53ecffd9427a5bfe219c8cc41b54089ef6f6be7b5d79b5455e0677f",
    "cell_types": "04fc18dacc29c3bf5ad6440e46990a97e8cb3ed2b4b96d62102d5062c9edd011",
    "at_cell_types": "ceeb5b2a4e32a61cd05e21ad8291940eea5f09fabfafcbbe7f87c53564a00253",
    "ea_cell_types": "790447733acdb3691ac0eaa596d114822082f4e6ffb3529f2f4a3f1f83061868",
}
LEVELS = ("High", "Medium", "Low", "Not detected", "Ascending", "Descending",
          "Not representative", "N/A")
COUNTS = "n_high n_medium n_low n_not_detected n_ascending n_descending n_not_representative n_na"


def hpa(folder, table):
    member = f"normal_ihc_{table}.tsv"
    path = folder / (member + ".zip")
    if hashlib.sha256(path.read_bytes()).hexdigest() != PINS[table]:
        raise ValueError(f"Expected pinned HPA 25.1 file {path.name}")
    with ZipFile(path) as archive, archive.open(member) as raw:
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t")
            next(reader)
            yield from reader


@contextmanager
def output(suffix, columns):
    with (ROOT / ("protein-context" + suffix)).open("wb") as raw:
        out = raw
        if suffix.endswith(".gz"):
            out = gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=raw, compresslevel=6)
        with io.TextIOWrapper(out, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns.split())
            yield writer


def gene_index(profiles, counts):
    with gzip.open(ROOT / "genes.tsv.gz", "rt", encoding="utf-8") as stream:
        genes = {r["gene_stable_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    accessions = defaultdict(set)
    with gzip.open(ROOT / "proteins.tsv.gz", "rt", encoding="utf-8") as stream:
        for protein in csv.DictReader(stream, delimiter="\t"):
            for key in protein["genes_by_hgnc"].split("|"):
                if key:
                    accessions[key].add(protein["accession"])
    columns = ("gene_stable_id hpa_symbol reliability gene_id symbol hgnc_id "
               "uniprot_candidates n_contexts " + COUNTS)
    with output("-genes.tsv.gz", columns) as writer:
        for key, (name, reliability) in sorted(profiles.items()):
            gene = genes.get(key, {})
            match = gene.get("gene_id", "")
            proteins = "|".join(sorted(accessions.get(match, ())))
            summary = counts[key]
            n_contexts = sum(summary.values()) - summary["N/A"]
            writer.writerow((key, name, reliability, match, gene.get("symbol", ""),
                             gene.get("hgnc_id", ""), proteins, n_contexts,
                             *(summary[level] for level in LEVELS)))


def context_index(folder, ids, counts):
    panels = []
    for table in ("cell_types", "at_cell_types", "ea_cell_types"):
        panels.append({(tissue, cell.casefold()): organ
                       for cell, tissue, organ in hpa(folder, table)})
    columns = ("context_id tissue ihc_tissue cell_type main_organ additional_organ "
               "extended_organ n_genes " + COUNTS)
    with output("-index.tsv", columns) as writer:
        for context, ident in sorted(ids.items()):
            tissue, _, cell = context
            key = (tissue, cell.casefold())
            summary = counts[ident]
            writer.writerow((ident, *context, *(p.get(key, "") for p in panels),
                             sum(summary.values()), *(summary[level] for level in LEVELS)))


def build(folder):
    ids, profiles = {}, {}
    by_gene, by_context = defaultdict(Counter), defaultdict(Counter)
    fields = "source_line gene_stable_id hpa_symbol context_id tissue ihc_tissue cell_type level reliability"
    with output(".tsv.gz", fields) as writer:
        for line, row in enumerate(hpa(folder, "data"), 2):
            gene, name, tissue, ihc, cell, level, reliability = row
            profile = profiles.setdefault(gene, (name, reliability))
            if profile != (name, reliability) or level not in LEVELS:
                raise ValueError(f"Unexpected source annotation at line {line}")
            by_gene[gene][level] += 1
            context = (tissue, ihc, cell)
            ident = ""
            if context != ("N/A", "N/A", "N/A"):
                # The first source line naming this tissue / IHC tissue / cell triple
                # provides a release-specific identifier. No cell ontology inference.
                ident = ids.setdefault(context, f"IHC25.1.{line}")
                by_context[ident][level] += 1
            writer.writerow((line, gene, name, ident, tissue, ihc, cell, level, reliability))
    gene_index(profiles, by_gene)
    context_index(folder, ids, by_context)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
