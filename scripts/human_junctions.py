"""Index the annotated human splice paths and local alternatives in GENCODE 50.

Supply the primary assembly GTF used for human_genome.py. Read its transcript
index as data only. Conventions and provenance are in docs/human-work/junctions.md.
"""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack, contextmanager
import csv
from dataclasses import dataclass, field
import gzip
import hashlib
import io
from pathlib import Path
import re

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
SHA256 = "89bbad69a8c89fee5fadec0a2f14a098752d27a4ef7f24e4de9bac681e1b18f4"
ATTR = re.compile(r'(\w+) "([^"]*)";')
EXON = re.compile(r'exon_number (\d+); exon_id "([^"]+)"')
LOCUS = ("gene_id", "symbol", "chrom", "strand")
PATHS = LOCUS + (
    "transcript_id", "transcript_type", "mRNA_start_NF", "mRNA_end_NF", "status",
    "exons", "exon_ids", "intervals", "junctions",
)
SITES = LOCUS + (
    "donor0", "acceptor0", "acceptors_at_donor", "donors_at_acceptor",
    "first", "internal", "last", "transcripts", "transcript_ids",
)
CHOICES = LOCUS + (
    "choice_id", "kind", "comparison", "anchor_donor0", "anchor_acceptor0",
    "options", "option", "transcripts", "transcript_ids",
)
COUNTS = (
    "transcripts", "exons", "single_exon", "spliced", "unresolved", "junction_uses",
    "junctions", "first_intervals", "last_intervals", "branching_donors",
    "branching_acceptors", "first", "last", "internal", "spanning", "choice_options",
)
SHARDS = ("a", "b", "c", "d")


def shard(chrom):
    if chrom.startswith("chr") and chrom[3:].isdigit():
        i = int(chrom[3:])
        if i <= 3:
            return "a"
        if i <= 8:
            return "b"
        if i <= 14:
            return "c"
    return "d"


@contextmanager
def table(suffix, columns):
    path = OUTPUT / f"junctions{suffix}.tsv.gz"
    with path.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        yield writer


@dataclass
class Transcript:
    tid: str
    kind: str
    start: int
    end: int
    start_nf: int
    end_nf: int
    issue: str = ""
    exons: list = field(default_factory=list)


def loci(path):
    """The pinned GTF groups complete transcripts and their exons under each gene."""
    locus, records = None, []
    with gzip.open(path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            chrom, _, kind, rest = line.split("\t", 3)
            if kind not in {"gene", "transcript", "exon"}:
                continue
            left, right, _, strand, _, attributes = rest.split("\t", 5)
            left, right = int(left) - 1, int(right)
            if kind == "exon":
                record = records[-1]
                # gene_id and transcript_id are the first two attributes here.
                _, gene, _, tid, _ = attributes.split('"', 4)
                if (gene, tid, chrom, strand) != (locus[0], record.tid, locus[2], locus[3]):
                    record.issue = "exon_parent"
                number, eid = EXON.search(attributes).groups()
                record.exons.append((int(number), eid, left, right))
                continue
            a = dict(ATTR.findall(attributes))
            if kind == "gene":
                if locus:
                    yield locus, records
                locus = a["gene_id"], a["gene_name"], chrom, strand
                records = []
            else:
                record = Transcript(
                    a["transcript_id"], a["transcript_type"], left, right,
                    int('tag "mRNA_start_NF";' in attributes), int('tag "mRNA_end_NF";' in attributes),
                )
                if (a["gene_id"], chrom, strand) != (locus[0], locus[2], locus[3]):
                    record.issue = "transcript_parent"
                records.append(record)
    if locus:
        yield locus, records


def transcript_index():
    index = {}
    with gzip.open(OUTPUT / "transcripts.tsv.gz", "rt", encoding="utf-8") as src:
        for row in csv.DictReader(src, delimiter="\t"):
            tid = row["transcript_id"]
            identity = (row["gene_id"], row["chrom"], row["strand"], int(row["start0"]), int(row["end0"]))
            index[tid] = None if tid in index else identity
    return index


def splice_path(locus, tx, index):
    gene, _, chrom, strand = locus
    if tx.issue:
        return tx.issue, []
    if tx.tid not in index:
        return "missing_transcript", []
    if index[tx.tid] is None:
        return "ambiguous_transcript", []
    if index[tx.tid] != (gene, chrom, strand, tx.start, tx.end):
        return "locus_mismatch", []
    if not tx.exons:
        return "no_exons", []
    if any(i != number for i, (number, *_) in enumerate(tx.exons, 1)):
        return "exon_order", []
    if min(e[2] for e in tx.exons) != tx.start or max(e[3] for e in tx.exons) != tx.end:
        return "outer_boundary", []
    joins = []
    for one, two in zip(tx.exons, tx.exons[1:]):
        d, a = (one[3], two[2]) if strand == "+" else (one[2], two[3])
        if (d >= a if strand == "+" else d <= a):
            return "nonpositive_gap", []
        joins.append((d, a))
    return ("spliced" if joins else "single_exon"), joins


def interval(span):
    return f"{span[0]}-{span[1]}"


def alternatives(records, support, acceptors, strand):
    """Group observed local paths without recombining exons from different transcripts."""
    groups = defaultdict(lambda: defaultdict(list))
    spans = defaultdict(list)
    for tid, exons, joins in records:
        for span in exons:
            spans[span].append(tid)
        if not joins:
            continue
        groups["first", "", joins[0][1]][interval(exons[0])].append(tid)
        groups["last", joins[-1][0], ""][interval(exons[-1])].append(tid)
        where = {acceptor: j for j, (_, acceptor) in enumerate(joins)}
        for i, (d, a) in enumerate(joins[:-1]):
            # A single internal exon bracketed by an upstream donor and downstream acceptor.
            groups["internal", d, joins[i + 1][1]][interval(exons[i + 1])].append(tid)
            # Longer internal paths are compared only with an observed direct splice.
            for other in acceptors[d]:
                j = where.get(other, -1)
                if j > i + 1:
                    option = ",".join(interval(e) for e in exons[i+1:j+1])
                    groups["internal", d, other][option].append(tid)

    # An annotated exon can also span both boundaries of an entire intron.
    gaps = sorted((min(d, a), max(d, a), d, a) for d, a in support)
    starts = [g[0] for g in gaps]
    for (left, right), ids in spans.items():
        for _, high, d, a in gaps[bisect_right(starts, left):bisect_left(starts, right)]:
            if high < right:
                groups["spanning", d, a]["continuous"].extend(ids)

    for (kind, d, a), options in sorted(groups.items()):
        if kind in {"internal", "spanning"} and (d, a) in support:
            options["direct"] = support[d, a]
        if len(options) < 2:
            continue
        if kind in {"first", "last"}:
            # First exons end at a donor. Last exons start at an acceptor.
            pos = int((kind == "first") == (strand == "+"))
            splice_edges = {s.split("-")[pos] for s in options}
            comparison = "outer_boundary_only" if len(splice_edges) == 1 else "splice_boundary"
        elif kind == "internal":
            comparison = "with_direct" if "direct" in options else "different_internal_exons"
        else:
            comparison = "direct_vs_continuous"
        yield kind, comparison, d, a, options


def emit(locus, transcripts, index, paths, sites, choices):
    counts = Counter(transcripts=len(transcripts))
    records, first_ends, last_ends = [], set(), set()
    acceptors, donors = defaultdict(set), defaultdict(set)
    support, roles = defaultdict(list), defaultdict(set)
    for tx in transcripts:
        tx.exons.sort()
        status, joins = splice_path(locus, tx, index)
        spans = [(left, right) for _, _, left, right in tx.exons]
        paths.writerow((
            *locus, tx.tid, tx.kind, tx.start_nf, tx.end_nf, status, len(spans),
            "|".join(e[1] for e in tx.exons), "|".join(map(interval, spans)),
            "|".join(f"{d}>{a}" for d, a in joins),
        ))
        counts["exons"] += len(spans)
        if status not in ("spliced", "single_exon"):
            counts["unresolved"] += 1
            continue
        counts[status] += 1
        records.append((tx.tid, spans, joins))
        if joins:
            first_ends.add(spans[0])
            last_ends.add(spans[-1])
        counts["junction_uses"] += len(joins)
        for i, (d, a) in enumerate(joins):
            acceptors[d].add(a)
            donors[a].add(d)
            support[d, a].append(tx.tid)
            if i == 0:
                roles[d, a].add("first")
            if i == len(joins) - 1:
                roles[d, a].add("last")
            if 0 < i < len(joins) - 1:
                roles[d, a].add("internal")

    counts.update(
        junctions=len(support), first_intervals=len(first_ends), last_intervals=len(last_ends),
        branching_donors=sum(len(v) > 1 for v in acceptors.values()),
        branching_acceptors=sum(len(v) > 1 for v in donors.values()),
    )
    for (d, a), ids in sorted(support.items()):
        use = roles[d, a]
        sites.writerow((*locus, d, a, len(acceptors[d]), len(donors[a]),
                        int("first" in use), int("internal" in use), int("last" in use),
                        len(ids), "|".join(ids)))

    for kind, comparison, d, a, options in alternatives(records, support, acceptors, locus[3]):
        key = f"{locus[0]}:{kind}:{d}>{a}"
        counts[kind] += 1
        counts["choice_options"] += len(options)
        for option, ids in sorted(options.items()):
            choices.writerow((*locus, key, kind, comparison, d, a, len(options), option,
                              len(ids), "|".join(ids)))
    return counts


def build(path):
    digest = hashlib.sha256()
    with path.open("rb") as raw:
        for chunk in iter(lambda: raw.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != SHA256:
        raise ValueError("Expected GENCODE release 50 comprehensive primary assembly GTF")

    index = transcript_index()
    totals = defaultdict(Counter)
    with ExitStack() as stack:
        genes = stack.enter_context(table("", (*LOCUS, "shard", *COUNTS)))
        tables = {
            key: [stack.enter_context(table(f"-{name}-{key}", columns))
                  for name, columns in (("paths", PATHS), ("sites", SITES), ("choices", CHOICES))]
            for key in SHARDS
        }
        for locus, transcripts in loci(path):
            key = shard(locus[2])
            counts = emit(locus, transcripts, index, *tables[key])
            genes.writerow((*locus, key, *(counts[k] for k in COUNTS)))
            totals[key].update(counts)
            totals[key]["genes"] += 1

    with (OUTPUT / "junctions-index.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("shard", "genes", *COUNTS))
        for key in (*SHARDS, "all"):
            values = totals[key] if key != "all" else sum(totals.values(), Counter())
            writer.writerow((key, values["genes"], *(values[k] for k in COUNTS)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("annotation", type=Path)
    build(cli.parse_args().annotation)
