"""Find source evidence and contribution leads for one human gene or accession."""

import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import gzip
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "docs/human-work"
FILE_FIELDS = (
    ("stock_and_text", "stock and text"), ("helper", "helper call"),
    ("accession_text", "accession text"), ("symbol_text", "symbol text"),
    ("stock_name", "stock name"), ("filename", "filename"), ("set_aside", "set aside"),
)


def rows(name, field=None, wanted=()):
    """Read a table once, materializing only rows with the requested exact key."""
    with gzip.open(DATA / f"{name}.tsv.gz", "rt", encoding="utf-8", newline="") as src:
        reader = csv.reader(src, delimiter="\t")
        header = next(reader)
        column = header.index(field) if field else None
        for values in reader:
            if column is None or values[column] in wanted:
                yield dict(zip(header, values, strict=True))


def count(value, singular, plural=None):
    word = singular if int(value) == 1 else (plural or singular + "s")
    return f"{value} {word}"


def ids(text):
    return text.split("|") if text else []


def resolve(query):
    # Keep every exact route, even if a symbol coincides with another identifier.
    matches = defaultdict(list)
    for gene in rows("genes"):
        for key, label in (("symbol", "symbol"), ("gene_id", "versioned ID"),
                           ("gene_stable_id", "stable ID")):
            if gene[key] == query:
                matches[gene["gene_id"]].append(label)
    for protein in rows("proteins-work", "accession", {query}):
        for gene in ids(protein["genes_by_hgnc"]):
            matches[gene].append("accession via HGNC")
        if not protein["genes_by_hgnc"]:
            return matches, protein
    return matches, None


def site_order(site):
    # Order by the available coordinate matches, then 5' to 3' on the locus.
    pos = int(site["tss0"])
    return (not site["exact_peaks"], not site["peaks"], not site["elements"],
            pos if site["strand"] == "+" else -pos)


def show_sites(gene, sites, limit):
    print(f"  Starts  {gene['n_starts']} stranded, {count(gene['n_touch_screen'], 'SCREEN overlap')}, "
          f"{count(gene['n_touch_peak'], 'FANTOM5 overlap')}")
    print(f"          {count(gene['n_touch_exact'], 'exact CAGE base')}, "
          f"{gene['n_touch_screen_exact']} exact with SCREEN, "
          f"{sum(int(s['n_genes_at_start']) > 1 for s in sites)} shared with other genes")
    for s in sorted(sites, key=site_order)[:limit]:
        parts = [s["start_id"]]
        if s["exact_peaks"]:
            parts.append("CAGE exact " + s["exact_peaks"])
        elif s["peaks"]:
            parts.append("CAGE overlap " + s["peaks"])
        if s["elements"]:
            parts.append("SCREEN " + ", ".join(
                f"{eid} ({kind})" for eid, kind in zip(
                    s["elements"].split(";"), s["element_classes"].split(";"), strict=True)))
        example = s["transcripts"].split(";")[0]
        more = int(s["n_transcripts"]) - 1
        parts.append(example + (f" +{more} more" if more else ""))
        if int(s["incomplete_count"]):
            parts.append(f"{s['incomplete_count']} start-NF flagged")
        if int(s["n_genes_at_start"]) > 1:
            parts.append(f"{s['n_genes_at_start']} loci")
        print("    " + "  |  ".join(parts))


def cage_selection(requested):
    if not requested:
        return {}
    with (DATA / "cage-counts-depth.tsv").open() as source:
        depths = {r["library_id"]: r["mapped"] for r in csv.DictReader(source, delimiter="\t")}
    with (DATA / "cage-samples.tsv").open() as source:
        choices = list(csv.DictReader(source, delimiter="\t"))
    selected = {}
    for value in requested:
        found = [r for r in choices if r["selected"] == "1" and
                 (value in (r["library_id"], r["sample_label"]) or
                  (value.startswith(("CL:", "UBERON:")) and value in r["ontology_ids"].split("|")))]
        if not found:
            raise SystemExit(f"No selected FANTOM5 label, ontology ID or library {value!r}. See cage-samples.tsv.")
        for r in found:
            key = r["library_id"]
            selected[key] = (r["sample_label"], depths[key])
    return selected


def show_cage(gene, sites, libraries):
    """Display a measurement once even when several starts share a peak."""
    if not libraries:
        return
    from human_cage_counts import SHARD_OF

    hits = defaultdict(list)
    for site in sites:
        exact = set(site["exact_peaks"].split(";"))
        for peak in filter(None, site["peaks"].split(";")):
            kind = "exact" if peak in exact else "overlap"
            hits[peak].append(f"{site['tss0']} {kind}")
    print("  FANTOM5 hg38_v7  Same-strand CAGE peaks and raw tag counts")
    if not hits:
        print("    No overlapping peak to query. No count assigned.")
        return
    for library, (label, depth) in libraries.items():
        print(f"    {library}  {label}  {depth} mapped")
    shard = "cage-counts-" + SHARD_OF[gene["chrom"]]
    for row in rows(shard, "tss_id", hits):
        peak = row["tss_id"]
        print(f"    {peak}  |  {', '.join(hits[peak])}  |  " +
              "  ".join(f"{k}={row[k]}" for k in libraries))


def show_expression(gene, row, top):
    if row is None:
        print("  HPA 25.1 RNA  No linked cell-type profile")
        return
    label = f" ({row['hpa_symbol']})" if row["hpa_symbol"] != gene["symbol"] else ""
    positive = int(row["n_reported"]) - int(row["n_reported_zero"])
    print(f"  HPA 25.1 RNA{label}  {positive} positive, {row['n_reported_zero']} reported zero, "
          f"{row['n_unreported']} blank")
    # The matrix stores cell-type labels verbatim after the coverage fields.
    fields = list(row)
    values = [(Decimal(row[k]), k) for k in fields[fields.index("n_unreported") + 1:] if row[k]]
    for value, cell in sorted(values, key=lambda pair: (-pair[0], pair[1]))[:top]:
        if value > 0:
            print(f"    {row[cell]} nCPM  {cell}")


def show_staining(staining):
    if not staining:
        print("  HPA 25.1 protein  No linked tissue record")
        return
    for r in staining:
        if not int(r["n_contexts"]):
            print(f"  HPA 25.1 protein  {r['gene_stable_id']}  No named context")
            continue
        print(f"  HPA 25.1 protein  {r['n_contexts']} tissue and cell contexts  ({r['reliability']})")
        print(f"    High {r['n_high']}, Medium {r['n_medium']}, Low {r['n_low']}, "
              f"Not detected {r['n_not_detected']}, Ascending {r['n_ascending']}, "
              f"Descending {r['n_descending']}, Not representative {r['n_not_representative']}")
        print(f"    python3 scripts/human_work.py protein-context gene_stable_id={r['gene_stable_id']}")


def hormone_links(matches):
    links = defaultdict(set)
    for r in rows("ligands-components"):
        for gid in ids(r["gene_ids"]):
            if gid in matches:
                links[gid].add((r["record_id"], r["side"]))
    return links, {r["record_id"]: r for r in rows("ligands")}


def show_hormones(roles, hormones, limit):
    if roles:
        print(f"  Hormone inventory  {count(len(roles), 'role')}, including alternatives")
        for key, side in sorted(roles)[:limit]:
            r = hormones[key]
            print(f"    {key}  ({side})  {r['hormone']}  |  receptor {r['receptor_label']}  [{r['status']}]")


def show_protein(protein, owner, limit):
    acc = protein["accession"]
    genes = ids(protein["genes_by_hgnc"])
    note = ""
    if len(genes) > 1:
        note = "  Ambiguous loci " + ", ".join(genes)
    if not genes:
        note = "  No exact HGNC locus link"
    print(f"  Reviewed protein  {acc}  {protein['symbol']}{note}")
    print(f"    Reactome events  {protein['exact_reactome_events']} direct/component, "
          f"{protein['possible_reactome_events']} possible only")
    print(f"    Assemblies  {protein['curated_assemblies']} curated, "
          f"{protein['predicted_assemblies']} predicted  |  "
          f"{count(protein['annotated_features'], 'UniProt feature')}")
    if owner.get("other_accessions"):
        print("    Other accessions sharing a symbol  " + ", ".join(ids(owner["other_accessions"])))
    leads = [(kind, path) for field, kind in FILE_FIELDS for path in ids(owner.get(field, ""))]
    if leads:
        print(f"    {count(len(leads), 'candidate file')} under runs/contributions/")
        for kind, path in leads[:limit]:
            print(f"      {path}  ({kind})")
    else:
        print("    No contribution file lead")
    if owner.get("gem"):
        print("    Human-GEM mapping  " + ", ".join(ids(owner["gem"])) + "  (see owners-gem)")


def report(args):
    matches, unplaced = resolve(args.query)
    if not matches and not unplaced:
        return False
    libraries = cage_selection(args.cage)
    loci = list(rows("genes-work", "gene_id", matches))
    accessions = {acc for gene in loci for field in ("reviewed_accessions", "ambiguous_accessions")
                  for acc in ids(gene[field])}
    if unplaced:
        accessions.add(args.query)
    proteins = {r["accession"]: r for r in rows("proteins-work", "accession", accessions)}
    owners = {r["accession"]: r for r in rows("owners", "accession", accessions)}
    profiles = {r["gene_id"]: r for r in rows("expression", "gene_id", matches)}
    staining = defaultdict(list)
    for r in rows("protein-context-genes", "gene_id", matches):
        staining[r["gene_id"]].append(r)
    roles, hormones = hormone_links(matches)
    sites = defaultdict(list)
    for r in rows("sites", "gene_id", matches):
        sites[r["gene_id"]].append(r)

    print(f"GENCODE 50  |  {count(len(loci), 'matching locus', 'matching loci')}  |  GRCh38.p14")
    for gene in loci:
        gid = gene["gene_id"]
        print(f"\n{gene['symbol']}  {gid}  {gene['gene_type']}  "
              f"{gene['chrom']} ({gene['strand']})  [{', '.join(matches[gid])}]")
        print(f"  RNA paths  {count(gene['n_transcripts'], 'transcript')}, {count(gene['junctions'], 'junction')}, "
              f"{count(gene['splice_choices'], 'local comparison')}  (junctions-choices-{gene['junction_shard']})")
        show_sites(gene, sites[gid], args.sites)
        show_cage(gene, sites[gid], libraries)
        print(f"  Regulatory pairs by endpoint  target {gene['target_pairs']} unique + "
              f"{gene['ambiguous_target_pairs']} ambiguous, regulator {gene['regulator_pairs']} unique + "
              f"{gene['ambiguous_regulator_pairs']} ambiguous")
        show_expression(gene, profiles.get(gid), args.top)
        show_staining(staining[gid])
        show_hormones(roles[gid], hormones, args.hormones)
        links = ids(gene["reviewed_accessions"]) + ids(gene["ambiguous_accessions"])
        if not links:
            print("  No reviewed protein linked via HGNC")
        for acc in links:
            show_protein(proteins[acc], owners.get(acc, {}), args.files)
    if unplaced:
        show_protein(unplaced, owners.get(args.query, {}), args.files)
    print("\nCoordinate matches, RNA summaries and source references alone do not establish activity.")
    return True


def nonnegative(value):
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("expected a nonnegative integer")
    return number


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("query", help="Exact GENCODE symbol, stable or versioned ENSG ID, or reviewed accession")
    cli.add_argument("--top", type=nonnegative, default=3, help="Highest positive HPA cell-type values per locus")
    cli.add_argument("--cage", action="append", help="Exact selected FANTOM5 label, CL/UBERON ID or library, repeatable")
    cli.add_argument("--sites", type=nonnegative, default=2, help="Start examples per locus")
    cli.add_argument("--files", type=nonnegative, default=2, help="Source locations per accession")
    cli.add_argument("--hormones", type=nonnegative, default=3, help="Hormone record and role examples per locus")
    args = cli.parse_args()
    if not args.query.strip() or not report(args):
        cli.exit(1, "No exact match. Check the GENCODE symbol, ENSG version or reviewed accession.\n")
