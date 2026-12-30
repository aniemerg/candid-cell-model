"""Extract conservative HGNC family groups for family-blocked validation.

Usage: python extract_families.py hgnc_complete_set.txt
"""
import csv
import gzip
import hashlib
import io
from pathlib import Path
import sys
from collections import defaultdict

HERE = Path(__file__).resolve().parent
SHA = "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165"


def extract(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != SHA:
        raise ValueError("Unexpected HGNC snapshot")
    groups, labels, genes = defaultdict(set), {}, set()
    with open(path, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["status"] != "Approved" or row["locus_group"] != "protein-coding gene":
                continue
            symbol = row["symbol"]
            genes.add(symbol)
            for gid, label in zip(row["gene_group_id"].split("|"), row["gene_group"].split("|")):
                if gid and "family" in label.lower():
                    groups[gid].add(symbol)
                    labels[gid] = label
    # Restrict to reasonably specific named families. Overlapping families are
    # joined so their members cannot leak across folds.
    groups = {g: members for g, members in groups.items() if 2 <= len(members) <= 100}
    parent = {g: g for g in genes}

    def root(g):
        while parent[g] != g:
            parent[g] = parent[parent[g]]
            g = parent[g]
        return g

    for members in groups.values():
        roots = sorted({root(g) for g in members})
        for g in roots[1:]:
            parent[g] = roots[0]
    memberships = defaultdict(list)
    for gid, members in groups.items():
        for gene in members:
            memberships[gene].append(gid)
    with (HERE / "family_groups.csv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                w = csv.writer(out, lineterminator="\n")
                w.writerow(("gene_symbol", "family_component", "family_ids"))
                for gene in sorted(genes):
                    w.writerow((gene, root(gene), "|".join(sorted(memberships[gene]))))


if __name__ == "__main__":
    extract(sys.argv[1])
