#!/usr/bin/env python3
"""Link GENCODE 50 gene starts to SCREEN v4 intervals and FANTOM5 robust peaks.

Retain each (gene_id, start_id) independent of coverage, reported gene
assignment of overlapping peaks, or transcript biotype. See sites.md.
"""
import bisect
import csv
import gzip
import io
import sys
from collections import defaultdict
from pathlib import Path


def _open_tsv(path):
    fh = gzip.open(path, "rt", encoding="utf-8", newline="")
    return fh, csv.DictReader(fh, delimiter="\t")


def _sorted_join(items):
    return ";".join(sorted(items)) if items else ""


def _sort_by_start(by_chrom):
    for rows in by_chrom.values():
        rows.sort(key=lambda r: r[0])
    return by_chrom


def load_transcripts(path):
    """Return {(gene_id, start_id): record}."""
    sites = {}
    fh, reader = _open_tsv(path)
    try:
        for row in reader:
            key = (row["gene_id"], row["start_id"])
            nf = row["mRNA_start_NF"].strip() == "1"
            rec = sites.get(key)
            if rec is None:
                sites[key] = {
                    "symbol": row.get("symbol", ""),
                    "chrom": row["chrom"],
                    "strand": row["strand"],
                    "tss0": int(row["tss0"]),
                    "transcripts": [row["transcript_id"]],
                    "incomplete": 1 if nf else 0,
                }
            else:
                rec["transcripts"].append(row["transcript_id"])
                if nf:
                    rec["incomplete"] += 1
    finally:
        fh.close()
    return sites


def load_elements(path):
    """chrom -> start0-sorted [(start0, end0, element, class)]."""
    by_chrom = defaultdict(list)
    fh, reader = _open_tsv(path)
    try:
        for row in reader:
            by_chrom[row["chrom"]].append(
                (int(row["start0"]), int(row["end0"]),
                 row["element"], sys.intern(row["class"])))
    finally:
        fh.close()
    return _sort_by_start(by_chrom)


def load_promoters(path):
    """chrom -> start0-sorted [(start0, end0, strand, tss_id, start_id)]."""
    by_chrom = defaultdict(list)
    fh, reader = _open_tsv(path)
    try:
        for row in reader:
            by_chrom[row["chrom"]].append(
                (int(row["start0"]), int(row["end0"]),
                 row["strand"], row["tss_id"], row.get("start_id", "")))
    finally:
        fh.close()
    return _sort_by_start(by_chrom)


class _Intervals:
    """Start0-sorted intervals with a prefix-max end0 index for containment."""

    def __init__(self, rows):
        self.rows = rows
        self.starts = [r[0] for r in rows]
        pmax = []
        m = None
        for r in rows:
            e = r[1]
            m = e if m is None or e > m else m
            pmax.append(m)
        self.pmax = pmax

    def containing(self, tss0, strand=None):
        """Rows with start0 <= tss0 < end0 (optional strand equality)."""
        rows = self.rows
        if not rows:
            return []
        limit = bisect.bisect_right(self.starts, tss0)
        # First index whose prefix-max end0 exceeds tss0; earlier rows cannot
        # overlap, so only [lo, limit) needs checking.
        lo = bisect.bisect_right(self.pmax, tss0, 0, limit)
        return [r for r in rows[lo:limit]
                if r[1] > tss0 and (strand is None or r[2] == strand)]


def process(sites, elements, promoters, out_sites, out_genes):
    by_start = defaultdict(int)
    gene_symbol = {}
    for (gid, sid), rec in sites.items():
        by_start[sid] += 1
        gene_symbol[gid] = rec["symbol"]

    counts = {"rows": len(sites), "genes": 0, "screen": 0, "peak": 0,
              "exact": 0, "screen_and_exact": 0}
    gene_stats = defaultdict(lambda: [0, 0, 0, 0, 0, 0])

    out_sites.writerow([
        "gene_id", "symbol", "start_id", "chrom", "strand", "tss0",
        "n_transcripts", "incomplete_count", "transcripts", "elements",
        "element_classes", "peaks", "exact_peaks", "n_genes_at_start"])

    e_idx = {c: _Intervals(r) for c, r in elements.items()}
    p_idx = {c: _Intervals(r) for c, r in promoters.items()}

    ordered = sorted(sites.items(),
                     key=lambda kv: (kv[1]["chrom"], kv[1]["tss0"],
                                     kv[0][0], kv[0][1]))
    for (gid, sid), rec in ordered:
        chrom, tss0, strand = rec["chrom"], rec["tss0"], rec["strand"]

        ei = e_idx.get(chrom)
        e_hits = ei.containing(tss0) if ei else []
        e_ids = sorted((h[2], h[3]) for h in e_hits)

        pi = p_idx.get(chrom)
        p_hits = pi.containing(tss0, strand) if pi else []
        p_ids = {h[3] for h in p_hits}
        exact_ids = {h[3] for h in p_hits if h[4] == sid}

        has_screen = bool(e_ids)
        has_peak = bool(p_ids)
        has_exact = bool(exact_ids)
        n_tx = len(rec["transcripts"])

        out_sites.writerow([
            gid, rec["symbol"], sid, chrom, strand, tss0, n_tx, rec["incomplete"],
            _sorted_join(rec["transcripts"]), ";".join(e for e, _ in e_ids),
            ";".join(k for _, k in e_ids), _sorted_join(p_ids),
            _sorted_join(exact_ids), by_start[sid]])

        counts["screen"] += has_screen
        counts["peak"] += has_peak
        counts["exact"] += has_exact
        counts["screen_and_exact"] += has_screen and has_exact

        gs = gene_stats[gid]
        gs[0] += 1
        gs[1] += rec["incomplete"] < n_tx
        gs[2] += has_screen
        gs[3] += has_peak
        gs[4] += has_exact
        gs[5] += has_screen and has_exact

    out_genes.writerow([
        "gene_id", "symbol", "n_starts", "n_starts_without_nf",
        "n_touch_screen", "n_touch_peak", "n_touch_exact",
        "n_touch_screen_exact"])
    counts["genes"] = len(gene_stats)
    for gid in sorted(gene_stats, key=lambda g: (gene_symbol.get(g, ""), g)):
        out_genes.writerow([gid, gene_symbol.get(gid, "")] + gene_stats[gid])
    return counts


def main(argv):
    if len(argv) != 2:
        sys.stderr.write("usage: python human_sites.py DIRECTORY\n")
        return 2
    d = Path(argv[1])
    sites = load_transcripts(d / "transcripts.tsv.gz")
    elements = load_elements(d / "elements.tsv.gz")
    promoters = load_promoters(d / "promoters.tsv.gz")

    # Deterministic gzip: no stored name, mtime=0. The TextIOWrapper is
    # detached after flushing so the GzipFile closes its own member cleanly.
    with open(d / "sites.tsv.gz", "wb") as raw_s, \
            open(d / "sites-genes.tsv.gz", "wb") as raw_g, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw_s,
                          mtime=0) as gz_s, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw_g,
                          mtime=0) as gz_g:
        text_s = io.TextIOWrapper(gz_s, encoding="utf-8", newline="")
        text_g = io.TextIOWrapper(gz_g, encoding="utf-8", newline="")
        writer_s = csv.writer(text_s, delimiter="\t", lineterminator="\n")
        writer_g = csv.writer(text_g, delimiter="\t", lineterminator="\n")
        try:
            counts = process(sites, elements, promoters, writer_s, writer_g)
            text_s.flush()
            text_g.flush()
        finally:
            text_s.detach()
            text_g.detach()

    print("rows=%d genes=%d screen=%d peak=%d exact=%d screen_and_exact=%d" % (
        counts["rows"], counts["genes"], counts["screen"], counts["peak"],
        counts["exact"], counts["screen_and_exact"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
