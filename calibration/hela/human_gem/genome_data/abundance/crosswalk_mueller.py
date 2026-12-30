"""Crosswalk published HeLa abundance data; no model imports or simulation."""

import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path


def read_csv(path, delimiter=","):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def tokens(value):
    return {x.strip() for x in value.split(";") if x.strip()}


def canonical(value):
    return value.split("-")[0]


def write_csv(path, rows, fields):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in [
        "genes",
        "paxdb",
        "primary_groups",
        "protein_gene_map",
        "baseline_mapping",
        "baseline_abundance",
        "output",
    ]:
        parser.add_argument("--" + name.replace("_", "-"), type=Path, required=True)
    args = parser.parse_args()
    genes = read_csv(args.genes, "\t")
    baseline = {r["ensembl"]: r for r in read_csv(args.baseline_mapping)}
    frozen = {r["accession"]: r for r in read_csv(args.baseline_abundance)}
    annotation = {r["accession"]: tokens(r["gene"]) for r in read_csv(args.protein_gene_map, "\t")}
    lines = args.paxdb.read_text().splitlines()
    header = next(i for i, s in enumerate(lines) if s.startswith("#gene_name\t"))
    source = list(csv.DictReader([lines[header][1:]] + lines[header + 1 :], delimiter="\t"))
    by_ensp = collections.defaultdict(list)
    for line_number, row in enumerate(source, start=header + 2):
        row["line"] = line_number
        by_ensp[row["string_external_id"].split(".")[-1]].append(row)
    ensp_genes = collections.defaultdict(set)
    for gene in genes:
        for ensp in tokens(gene["geneENSPID"]):
            ensp_genes[ensp].add(gene["genes"])
    groups = read_csv(args.primary_groups)
    by_accession = collections.defaultdict(dict)
    for row_number, row in enumerate(groups, start=2):
        for accession in tokens(row["Protein IDs"]):
            by_accession[canonical(accession)][row_number] = row

    output = []
    for gene in sorted(genes, key=lambda g: g["genes"]):
        ensembl, symbol = gene["genes"], gene["geneSymbols"]
        hits = [(ensp, r) for ensp in sorted(tokens(gene["geneENSPID"])) for r in by_ensp[ensp]]
        primary = {}
        for accession in tokens(gene["geneUniProtID"]):
            primary.update(by_accession[canonical(accession)])
        known = set()
        unknown = set()
        for row in primary.values():
            for accession in tokens(row["Protein IDs"]):
                key = canonical(accession)
                if key in annotation:
                    known.update(annotation[key])
                else:
                    unknown.add(key)
        new_positive = any(float(r["LFQ intensity HeLa_new"]) > 0 for r in primary.values())
        aliases = tokens(gene["geneAliases"]) | {symbol}
        reasons = []
        if not hits:
            reasons.append("not_detected_in_paxdb_panel")
        elif len(hits) != 1:
            reasons.append("multiple_paxdb_rows_no_aggregation")
        elif ensp_genes[hits[0][0]] != {ensembl}:
            reasons.append("shared_pinned_ensp")
        elif hits[0][1]["gene_name"] not in aliases:
            reasons.append("paxdb_symbol_not_pinned_symbol_or_alias")
        if len(primary) != 1:
            reasons.append("primary_group_absent" if not primary else "multiple_primary_groups")
        if known != {symbol}:
            reasons.append("primary_reviewed_gene_ambiguous_or_unresolved")
        if not new_positive:
            reasons.append("primary_hela_new_not_positive")
        base = baseline[ensembl]
        reference = frozen.get(base["accession"], {})
        positive = not reasons
        role = "additional_candidate" if not base["accession"] else "overlap_reference"
        if role == "overlap_reference" and base["match"] != "uniprot_exact":
            reasons.append("baseline_not_exact_uniprot")
            positive = False
        p_rows = sorted(primary)
        row = {
            "ensembl": ensembl,
            "symbol": symbol,
            "upstream_uniprot": gene["geneUniProtID"],
            "role": role,
            "identity_eligible": str(positive).lower(),
            "exclusion_reasons": ";".join(reasons),
            "paxdb_ensp": ";".join(ensp for ensp, _ in hits),
            "paxdb_gene": ";".join(r["gene_name"] for _, r in hits),
            "paxdb_source_lines": ";".join(str(r["line"]) for _, r in hits),
            "paxdb_abundance_ppm": hits[0][1]["abundance"] if len(hits) == 1 else "",
            "paxdb_peptide_intensity": hits[0][1].get("peptide_intensity", "")
            if len(hits) == 1
            else "",
            "primary_table4_rows": ";".join(map(str, p_rows)),
            "primary_group_ids": " | ".join(primary[i]["Protein IDs"] for i in p_rows),
            "primary_known_reviewed_genes": ";".join(sorted(known)),
            "primary_unmapped_accession_count": len(unknown),
            "primary_group_fully_resolved": str(bool(primary) and not unknown).lower(),
            "strict_reference_eligible": str(
                positive and not unknown and role == "overlap_reference"
            ).lower(),
            "primary_hela_new_lfq": primary[p_rows[0]]["LFQ intensity HeLa_new"]
            if len(primary) == 1
            else "",
            "primary_hela_old_lfq": primary[p_rows[0]]["LFQ intensity HeLa_old"]
            if len(primary) == 1
            else "",
            "baseline_match": base["match"],
            "baseline_accession": base["accession"],
            "baseline_input_copies": reference.get("input_copies", ""),
            "baseline_raw_median_copies": reference.get("raw_median", ""),
            "baseline_studies": reference.get("studies", ""),
            "baseline_study_min_copies": reference.get("study_min", ""),
            "baseline_study_max_copies": reference.get("study_max", ""),
            "abundance_uncertainty": "not_reported_per_protein",
            "paxdb_id": "1741115303",
            "source_accession": "PXD014877",
            "source_license": "PaxDB_CC_BY_4.0;PRIDE_CC0",
        }
        output.append(row)
    args.output.mkdir(parents=True, exist_ok=True)
    fields = list(output[0])
    write_csv(args.output / "mueller_human_gem.csv.gz", output, fields)
    additional = [
        r
        for r in output
        if r["identity_eligible"] == "true" and r["role"] == "additional_candidate"
    ]
    controls = [
        r for r in output if r["identity_eligible"] == "true" and r["role"] == "overlap_reference"
    ]
    write_csv(args.output / "mueller_additional_candidates.csv", additional, fields)
    strict_controls = [r for r in controls if r["strict_reference_eligible"] == "true"]
    write_csv(args.output / "mueller_overlap_candidates.csv.gz", controls, fields)
    write_csv(args.output / "mueller_overlap_controls.csv.gz", strict_controls, fields)
    metadata = {}
    for line in lines[:header]:
        if ": " in line:
            key, value = line[1:].split(": ", 1)
            metadata[key] = value
    summary = {
        "source": metadata,
        "source_row_count": len(source),
        "human_gem_gene_count": len(output),
        "mapped_genes_before_identity_checks": sum(bool(r["paxdb_ensp"]) for r in output),
        "baseline_unmatched_before_identity_checks": sum(
            bool(r["paxdb_ensp"]) and r["role"] == "additional_candidate" for r in output
        ),
        "additional_identity_candidates": len(additional),
        "overlap_identity_candidates": len(controls),
        "overlap_fully_resolved_controls": len(strict_controls),
        "additional_symbols": [r["symbol"] for r in additional],
        "identity_eligibility_is_not_absolute_calibration": True,
        "uncertainty": "No per-protein error or active fraction in PaxDB. LFQ fields are presence/group checks, not copies.",
        "input_sha256": {
            name: hashlib.sha256(getattr(args, name).read_bytes()).hexdigest()
            for name in [
                "genes",
                "paxdb",
                "primary_groups",
                "protein_gene_map",
                "baseline_mapping",
                "baseline_abundance",
            ]
        },
    }
    (args.output / "mueller_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(
        json.dumps(
            {k: v for k, v in summary.items() if k not in {"source", "input_sha256"}}, indent=2
        )
    )


if __name__ == "__main__":
    main()
