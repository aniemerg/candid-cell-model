"""Link ENCODE prediction targets to independent FANTOM5 observations by cell class.

No enhancer is assigned to a GENCODE start. Candidate evidence only.
See docs/human-work/cell-links.md for provenance, credits and limitations.
"""
import csv
import gzip
import io
from collections import defaultdict

from human_cell_peaks import rows, DATA


def build(root):
    # Each source annotation uses the same candidate coordinates in both
    # methods. Collapse only a matching annotation/interval/gene/source TSS.
    files = {r["file"]: r["annotation"] for r in rows(root / "distal-index.tsv")}
    links = {r["cl_id"]: r for r in rows(root / "cell-links.tsv")}
    totals = defaultdict(lambda: [0, 0])
    for r in rows(root / "distal.tsv.gz"):
        if r["first_line"]:
            continue
        shared = r["other_model"] == "1"
        if shared and r["model"] == "ABC":
            continue
        key = (r["cl_id"], files[r["file"]], r["gene_stable_id"])
        totals[key][0] += 1
        totals[key][1] += int(shared)
    targets = defaultdict(list)
    for r in rows(root / "distal-targets.tsv.gz"):
        targets[r["gene_stable_id"]].append(r)
    needed = {c for c, _, _ in totals if links[c]["cage_libraries"]}
    available = {c: set() for c in needed}
    # Use a single tag only as a lookup flag. Keep peaks distinct even
    # when the same gene contains several exact representative bases.
    for r in rows(root / "cell-peaks.tsv.gz"):
        if r["exact_ids"]:
            for c in needed:
                if int(r[c]) > 0:
                    available[c].add(r["tss_id"])
    exact = defaultdict(set)
    for site in rows(root / "sites.tsv.gz"):
        if site["exact_peaks"]:
            exact[site["gene_id"]].update(site["exact_peaks"].split(";"))
    with (root / "cell-targets.tsv.gz").open("wb") as raw, gzip.GzipFile(
        filename="", fileobj=raw, mode="wb", compresslevel=6, mtime=0
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(("cl_id", "annotation", "gene_stable_id", "gene_id", "symbol",
                         "n_predictions", "n_both", "n_cage_libraries", "exact_peaks",
                         "exact_with_tags", "status"))
        for (c, annotation, stable), (n, shared) in sorted(totals.items()):
            for r in targets[stable]:
                gid = r["gene_id"]
                peaks = exact.get(gid, set())
                hits = peaks & available.get(c, set())
                if not gid:
                    status = "unplaced_target"
                elif not peaks:
                    status = "no_exact_peak"
                elif c not in available:
                    status = "no_matching_library"
                else:
                    status = "tagged_peak" if hits else "zero_at_exact_peaks"
                writer.writerow((c, annotation, stable, gid, r["symbol"], n, shared,
                                 links[c]["n_cage_libraries"], "|".join(sorted(peaks)),
                                 "|".join(sorted(hits)), status))


if __name__ == "__main__":
    build(DATA)
