"""Index direct human GOA records, ontology and protein/gene identifiers.

This is a data build. It reads no cell state. See docs/human-work/functions.md.
"""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
from pathlib import Path

from human_ids import build, compressed

OUT = Path(__file__).resolve().parents[1] / "docs/human-work"
PINS = {
    "hgnc_complete_set.txt": "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165",
    "proteins.tsv.gz": "acd5b1709052d43efa15f9b7cb3e6ccb6b7f430818fe50c8cfe604b2906fac94",
    "go-basic.obo": "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc",
    "goa_human.gaf.gz": "f89605b89a8692e9d5afd20cd12323f646666636ab3e72b314e253fce552f5fe",
    "goa_human_isoform.gaf.gz": "9c2329b3db71d2c1dc93d547b0304751223bc0cf99ec973bc9d6f56c56e3df5e",
    "goa_human_complex.gaf.gz": "7925192b0b62b10638f3dbbe5743b4faa5a2ce20d20528f92d52898fc1d076de",
    "goa_human_rna.gaf.gz": "e848b83bb7c9e52fc659536c8214e2387e570a30cdfc7b8b0699ab0836c70f85",
}
GAF = dict(protein="", isoform="_isoform", complex="_complex", rna="_rna")


def terms(path):
    record = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("["):
                if record:
                    yield record
                record = defaultdict(list) if line.strip() == "[Term]" else None
            elif record is not None and ": " in line:
                key, value = line.rstrip().split(": ", 1)
                record[key].append(value.split(" ! ")[0])
    if record:
        yield record


def read_graph(path):
    graph, lookup = {}, {}
    for term in terms(path):
        key = term["id"][0]
        if term["is_obsolete"]:
            continue
        parents = set(term["is_a"])
        for link in term["relationship"]:
            if link.startswith("part_of "):
                parents.add(link.split()[1])
        graph[key] = (term["namespace"][0], term["name"][0], parents,
                      "goslim_generic" in term["subset"], term["alt_id"])
        for alias in [key, *term["alt_id"]]:
            lookup[alias] = key
    return graph, lookup


def annotations(root, out, lookup):
    counts, summary, gaps = defaultdict(Counter), {}, Counter()
    for group, suffix in GAF.items():
        source = root / f"goa_human{suffix}.gaf.gz"
        subjects, tally = set(), Counter()
        with gzip.open(source, "rt", encoding="utf-8") as stream, compressed(out / f"go-{group}.tsv.gz") as dest:
            writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
            writer.writerow("source_line db accession symbol relation term reference evidence with_from aspect "
                            "type taxon date assigned_by extension form resolved_term".split())
            for number, line in enumerate(stream, 1):
                if line.startswith("!"):
                    continue
                fields = line.rstrip("\n\r").split("\t")
                db, acc, symbol, rel, term, ref, ev, via, aspect, _, _, kind, tax, date, by, ext, form = fields
                if tax.split("|")[0] != "taxon:9606":
                    raise ValueError((group, number, tax))
                subjects.add((db, acc, form))
                key = lookup.get(term, "")
                if not key:
                    gaps[term, aspect] += 1
                flag = "negated" if "NOT" in rel.split("|") else "nd" if ev == "ND" else "positive"
                tally[flag] += 1
                counts[key][flag] += 1
                if flag == "positive":
                    counts[key][group] += 1
                    if ev == "IEA":
                        counts[key]["electronic"] += 1
                # Keep the source line as the key, including separate lines for competing assertions.
                writer.writerow([number, db, acc, symbol, rel, term, ref, ev, via, aspect,
                                 kind, tax, date, by, ext, form, key])
        summary[group] = (len(subjects), sum(tally.values()), tally["negated"], tally["nd"])
    with (out / "go-sources.tsv").open("w") as f:
        print("group", "distinct_subjects", "lines", "negated", "nd", sep="\t", file=f)
        for group, row in summary.items():
            print(group, *row, sep="\t", file=f)
    with (out / "go-unplaced.tsv").open("w") as f:
        print("term", "aspect", "lines", sep="\t", file=f)
        for (term, aspect), n in sorted(gaps.items()):
            print(term, aspect, n, sep="\t", file=f)
    return counts


def write_terms(graph, counts, out):
    @lru_cache(None)
    def categories(key):
        result = {key} if graph[key][3] else set()
        for parent in graph[key][2]:
            result.update(categories(parent))
        return result

    groups = Counter()
    populated = Counter()
    with compressed(out / "go-terms.tsv.gz") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        fields = ["positive", "negated", "nd", "electronic", *GAF]
        writer.writerow(["term", "aspect", "name", "parents", "alternate_ids", "slim", *fields])
        for key, (aspect, name, parents, slim, aliases) in sorted(graph.items()):
            links = categories(key)
            groups.update(links)
            if counts[key]["positive"]:
                populated.update(links)
            writer.writerow([key, aspect, name, "|".join(sorted(parents)), "|".join(aliases),
                             "|".join(sorted(links)), *(counts[key][field] for field in fields)])
    with (out / "go-index.tsv").open("w", encoding="utf-8", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["term", "aspect", "name", "terms_including_self", "terms_with_positive_human_annotation"])
        for key in sorted(groups, key=lambda k: graph[k][:2]):
            writer.writerow([key, *graph[key][:2], groups[key], populated[key]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    root, out = args.directory, args.out
    for name, pin in PINS.items():
        path = root / name
        data = gzip.decompress(path.read_bytes()) if name == "proteins.tsv.gz" else path.read_bytes()
        if hashlib.sha256(data).hexdigest() != pin:
            raise ValueError(f"{name} differs from snapshot. See functions.md before updating.")
    build(root, out)
    graph, lookup = read_graph(root / "go-basic.obo")
    write_terms(graph, annotations(root, out, lookup), out)


if __name__ == "__main__":
    main()
