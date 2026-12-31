"""Index supplied ENCODE enhancer–gene predictions and separate SCREEN overlaps.

Inputs are pinned in docs/human-work/distal-sources.tsv. No nearest-gene search,
distance filter, model scoring or transfer of predictions to cCREs is performed.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from itertools import groupby
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1] / "docs/human-work"


@contextmanager
def output(name, columns):
    with (ROOT / name).open("wb") as raw:
        out = raw
        if name.endswith(".gz"):
            out = gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=6)
        with io.TextIOWrapper(out, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(columns.split())
            yield writer


def predictions(path, source, excluded=None):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t")
        columns = {name: i for i, name in enumerate(next(table))}
        abc = source["model"] == "ABC"
        target = columns["TargetGeneEnsembl_ID" if abc else "TargetGeneEnsemblID"]
        dist = columns["distance" if abc else "distanceToTSS.Feature"]
        for line, record in enumerate(table, 2):
            chrom, left, right, _, category = record[:5]
            if record[columns["CellType"]] != source["cell_type"]:
                raise ValueError(f"Unexpected biosample in {path.name} line {line}")
            if category == "promoter" or record[columns["isSelfPromoter"]].lower() == "true":
                if excluded is not None:
                    excluded[source["file"]] += 1
                continue
            if category not in ("genic", "intergenic"):
                raise ValueError(f"Unexpected element class {category}")
            span = (chrom, int(left), int(right))
            key = (span, record[target], record[columns["TargetGeneTSS"]])
            yield (line, key, category, record[columns["TargetGene"]],
                   record[dist], record[columns["Score"]])


def interval(span):
    return f"{span[0]}:{span[1]}-{span[2]}"


def registry(intervals):
    """Sweep BED intervals and keep every positive intersection on the same chromosome."""
    hits = defaultdict(list)
    with gzip.open(ROOT / "elements.tsv.gz", "rt", encoding="utf-8") as stream, \
            output("distal-elements.tsv.gz", "interval element class overlap_bp") as out:
        source = csv.reader(stream, delimiter="\t")
        next(source)
        for chrom, records in groupby(source, key=lambda r: r[2]):
            elems = sorted((int(r[3]), int(r[4]), r[0], r[6]) for r in records if r[1] == "GRCh38")
            index = 0
            active = []
            for start, end in sorted(intervals[chrom]):
                while index < len(elems) and elems[index][0] < end:
                    active.append(elems[index])
                    index += 1
                active = [element for element in active if element[1] > start]
                span = (chrom, start, end)
                for a, b, ident, kind in active:
                    overlap = min(b, end) - max(a, start)
                    if overlap > 0:
                        hits[span].append((ident, kind))
                        out.writerow((interval(span), ident, kind, overlap))
    return hits


def write_targets(symbols):
    with gzip.open(ROOT / "genes.tsv.gz", "rt", encoding="utf-8", newline="") as stream:
        genes = {g["gene_stable_id"]: g for g in csv.DictReader(stream, delimiter="\t")}
    with output("distal-targets.tsv.gz",
                "gene_stable_id source_symbols gene_id symbol gene_type") as out:
        for ident, names in sorted(symbols.items()):
            gene = genes.get(ident, {})
            out.writerow((ident, "|".join(sorted(names)), gene.get("gene_id", ""),
                          gene.get("symbol", ""), gene.get("gene_type", "")))


def build(folder):
    with (ROOT / "distal-sources.tsv").open(encoding="utf-8") as stream:
        sources = list(csv.DictReader(stream, delimiter="\t"))
    intervals, symbols = defaultdict(set), defaultdict(set)
    excluded = Counter()
    paths = {}
    for src in sources:
        path = folder / (src["file"] + ".bed.gz")
        if hashlib.sha256(path.read_bytes()).hexdigest() != src["sha256"]:
            raise ValueError(f"Expected pinned ENCODE file {path.name}")
        paths[src["file"]] = path
        for _, (span, gene, _), _, symbol, _, _ in predictions(path, src, excluded):
            intervals[span[0]].add(span[1:])
            symbols[gene].add(symbol)
    write_targets(symbols)
    hits = registry(intervals)
    del intervals

    fields = ("file line model cl_id interval source_class gene_stable_id source_symbol "
              "source_tss source_distance score other_model first_line n_registry dels")
    summary = ("file annotation model cl_id excluded_promoters retained distinct_keys shared_keys "
               "n_intervals n_targets min_score no_registry one_registry many_registry with_dels")
    with output("distal.tsv.gz", fields) as links, output("distal-index.tsv", summary) as stats:
        for annotation, group in groupby(sources, key=lambda r: r["annotation"]):
            first, second = group
            tables = [list(predictions(paths[src["file"]], src)) for src in (first, second)]
            keys = [{r[1] for r in table} for table in tables]
            shared = keys[0] & keys[1]
            for src, table, distinct in zip((first, second), tables, keys):
                seen, counts = {}, Counter()
                for line, key, kind, symbol, dist, score in table:
                    span, gene, tss = key
                    matches = hits.get(span, ())
                    dels = "|".join(element for element, label in matches if label == "dELS")
                    counts[min(2, len(matches))] += 1
                    counts["dels"] += bool(dels)
                    links.writerow((src["file"], line, src["model"], src["cl_id"], interval(span),
                                    kind, gene, symbol, tss, dist, score, int(key in shared),
                                    seen.get(key, ""), len(matches), dels))
                    seen.setdefault(key, line)
                stats.writerow((src["file"], annotation, src["model"], src["cl_id"],
                                excluded[src["file"]], len(table), len(distinct), len(shared),
                                len({k[0] for k in distinct}), len({k[1] for k in distinct}),
                                min((row[-1] for row in table), key=float),
                                counts[0], counts[1], counts[2], counts["dels"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
