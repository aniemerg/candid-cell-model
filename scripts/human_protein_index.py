#!/usr/bin/env python3
"""Join reviewed human proteins to Reactome, complexes, modifications, owners."""
import csv
import gzip
import io
import sys
from collections import defaultdict
from pathlib import Path

HEADER = ["accession", "symbol", "genes_by_hgnc", "exact_reactome_events",
          "possible_reactome_events", "curated_assemblies", "predicted_assemblies",
          "annotated_features", "source_lead"]


def read_table(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def build(directory):
    exact, seen, curated, predicted = (defaultdict(set) for _ in range(4))
    for row in read_table(directory / "reactome-participants.tsv.gz"):
        if row["namespace"] != "UniProt":
            continue
        event, acc, kind = row["event_id"], row["accession"], row["path_type"]
        seen[acc].add(event)
        if kind not in ("direct", "component", "possible"):
            raise ValueError(f"Unrecognized path {kind!r}")
        if kind in ("direct", "component"):
            exact[acc].add(event)
    for row in read_table(directory / "complexes-components.tsv.gz"):
        parent, cid, track = row["uniprot_parent"], row["complex_id"], row["track"]
        if parent and track == "curated":
            curated[parent].add(cid)
        elif parent and track == "predicted":
            predicted[parent].add(cid)
    retained = {r["accession"]: r["retained"] for r in read_table(directory / "modifications-proteins.tsv.gz")}
    owners = {r["accession"]: r["lookup"] for r in read_table(directory / "owners.tsv.gz")}
    proteins = {r["accession"]: r for r in read_table(directory / "proteins.tsv.gz")}
    out = []
    for acc in sorted(proteins):
        p = proteins[acc]
        out.append([
            acc, p.get("symbol", ""), p.get("genes_by_hgnc", ""),
            str(len(exact[acc])), str(len(seen[acc] - exact[acc])),
            str(len(curated[acc])), str(len(predicted[acc])),
            retained.get(acc, ""), owners.get(acc, "unresolved"),
        ])
    return out


def main(argv):
    if len(argv) != 2:
        sys.exit(f"usage: {Path(argv[0]).name} DIRECTORY")
    directory = Path(argv[1])
    table = build(directory)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(table)
    with open(directory / "proteins-work.tsv.gz", "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(buf.getvalue().encode("utf-8"))
    counts = [len(table), sum(r[3] == "0" for r in table),
              sum(r[5] == "0" for r in table), sum(r[8] == "unresolved" for r in table)]
    print("\n".join(map("\t".join, zip(("proteins", "zero_exact_reactome_events",
          "zero_curated_assemblies", "unresolved_owner_lookup"), map(str, counts)))))


if __name__ == "__main__":
    main(sys.argv)
