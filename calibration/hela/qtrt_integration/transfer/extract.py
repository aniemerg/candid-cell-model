"""Extract only QTRT1/QTRT2 rows from the supplied timing releases."""
import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
import hashlib
import json
from pathlib import Path
import re

import openpyxl

GENES = ("QTRT1", "QTRT2")
ALIASES = {"QTRT1": "QTRT1", "QTRT2": "QTRT2", "QTRTD1": "QTRT2"}
ACCESSIONS = {"NM_031209": "QTRT1", "NM_024638": "QTRT2"}
TOKEN = re.compile(r"\b(?:QTRT1|QTRT2|QTRTD1)\b", re.I)
URLS = {
    "kinetics.csv": "https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.1012059.s003",
    "annotation.csv": "https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=info:doi/10.1371/journal.pcbi.1012059.s005",
    "fuchs.xlsx": "https://static-content.springer.com/esm/art%3A10.1186%2Fgb-2014-15-5-r69/MediaObjects/13059_2014_3263_MOESM4_ESM.xlsx",
}


def read_csv(path):
    with path.open(encoding="cp1252", newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows)
        return header, list(rows)


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    try:
        x = Decimal(str(value))
        return x if x.is_finite() else None
    except InvalidOperation:
        return None


def mean(a, b):
    a, b = number(a), number(b)
    return "" if a is None or b is None else str((a + b) / 2)


def positive(value):
    value = number(value)
    return value is not None and value > 0


def candidates(value):
    return {ALIASES[m.upper()] for m in TOKEN.findall(str(value or ""))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path, help="Directory containing the three source files")
    parser.add_argument("output", type=Path, help="Fresh output directory")
    args = parser.parse_args()
    kh, kinetics = read_csv(args.sources / "kinetics.csv")
    ah, annotations = read_csv(args.sources / "annotation.csv")
    # Preserve positional columns. The release repeats a coverage header.
    kid, aid, aname = kh.index("3’UTR ID"), ah.index("3’UTR ID"), ah.index("Gene Name")
    by_id = defaultdict(list)
    for row in annotations:
        by_id[row[aid]].append(row)
    wanted = {
        row[aid] for row in annotations if candidates(row[aname])
    }
    mappings = []
    assigned = {}
    for uid in sorted(wanted):
        rows = by_id[uid]
        names = {r[aname].strip().upper() for r in rows}
        resolved = {ALIASES[n] for n in names if n in ALIASES}
        gene_ids = {r[ah.index("Gene ID")] for r in rows}
        unique = (len(resolved) == 1 and len(gene_ids) == 1
                  and all(n in ALIASES for n in names))
        gene = next(iter(resolved)) if unique else ""
        assigned[uid] = gene
        for row in rows:
            mappings.append({
                "utr_id": uid, "gene_id": row[ah.index("Gene ID")],
                "source_gene_name": row[aname], "resolved_gene": gene,
                "mapping_status": "unique" if unique else "ambiguous",
            })

    fields = {
        "nuclear_half_life_1_min": 1, "nuclear_half_life_2_min": 2,
        "nuclear_half_life_reported_average_min": 3,
        "cytosolic_half_life_1_min": 4, "cytosolic_half_life_2_min": 5,
        "cytosolic_half_life_reported_average_min": 6,
        "nuclear_rate_1_per_min": 7, "nuclear_rate_2_per_min": 8,
        "nuclear_rate_reported_average_per_min": 9,
        "cytosolic_rate_1_per_min": 10, "cytosolic_rate_2_per_min": 11,
        "cytosolic_rate_reported_average_per_min": 12,
        "coverage_column_14": 13, "coverage_column_15": 14,
        "coverage_column_16": 15, "coverage_column_17": 16,
        "nuclear_reliable": 17, "nuclear_and_cytosolic_reliable": 18,
    }
    expected = ("Nuclear Half-Life Sample 1 [min]", "Nuclear Half-Life Average [min]",
                "Reliability of Nuclear Half-Life Estimate",
                "Reliability of Nuclear and Cytosolic Half-Life Estimate")
    if tuple(kh[i] for i in (1, 3, 17, 18)) != expected:
        raise ValueError("Unexpected kinetics column layout")
    counts = Counter(r[kid] for r in kinetics)
    selected = []
    for row in kinetics:
        uid = row[kid]
        if uid not in wanted:
            continue
        item = {"utr_id": uid, "gene": assigned[uid], "kinetics_rows_for_id": counts[uid],
                **{name: row[i] for name, i in fields.items()}}
        item["nuclear_arithmetic_mean_min"] = mean(row[1], row[2])
        item["cytosolic_arithmetic_mean_min"] = mean(row[4], row[5])
        unique = bool(assigned[uid]) and counts[uid] == 1
        nuclear = (unique and row[17].strip() == "1"
                   and all(positive(row[i]) for i in (1, 2)))
        cytosolic = (nuclear and row[18].strip() == "1"
                     and all(positive(row[i]) for i in (4, 5)))
        item["nuclear_score_status"] = "eligible" if nuclear else "unscored"
        item["cytosolic_score_status"] = "eligible" if cytosolic else "unscored"
        item["score_status"] = "eligible" if nuclear or cytosolic else "unscored"
        selected.append(item)

    workbook = openpyxl.load_workbook(args.sources / "fuchs.xlsx", read_only=True, data_only=True)
    fuchs = []
    sheet_rows = []
    transcript_names = defaultdict(set)
    for sheet in workbook:
        rows = sheet.values
        header = next(rows, ())
        if not any(header):
            continue
        if tuple(header[:8]) != ("transcript", "name", "chr", "start", "end", "strand",
                                  "Velocity", "Confidence Interval"):
            raise ValueError("Unexpected Fuchs column layout")
        for rownum, row in enumerate(rows, 2):
            if not any(row):
                continue
            transcript = str(row[0] or "").strip().upper()
            name = str(row[1] or "").strip().upper()
            if transcript:
                transcript_names[transcript].add(name)
            sheet_rows.append((sheet.title, rownum, row, transcript, name))
    transcript_counts = Counter(t for _, _, _, t, _ in sheet_rows if t)
    for sheet, rownum, row, transcript, name in sheet_rows:
        accession_gene = ACCESSIONS.get(transcript.split(".")[0], "")
        if not candidates(name) and not accession_gene:
            continue
        names = transcript_names.get(transcript, set())
        named_gene = ALIASES.get(name, "")
        unique = (bool(named_gene) and len(names) == 1
                  and (not accession_gene or accession_gene == named_gene))
        gene = named_gene if unique else ""
        interval = number(row[7])
        eligible = (unique and bool(transcript) and transcript_counts[transcript] == 1
                    and positive(row[6]) and interval is not None
                    and 0 <= interval <= Decimal("0.5"))
        fuchs.append({"sheet": sheet, "row": rownum, "transcript": row[0],
                      "source_name": row[1], "gene": gene,
                      "mapping_status": "unique" if unique else "ambiguous",
                      "chromosome": row[2], "start": row[3], "end": row[4],
                      "strand": row[5], "velocity_kb_per_min": row[6],
                      "confidence_interval_kb_per_min": row[7],
                      "score_status": "eligible" if eligible else "unscored"})
    workbook.close()
    coverage = []
    for gene in GENES:
        ids = [u for u in sorted(wanted) if assigned[u] == gene]
        kr = [r for r in selected if r["gene"] == gene]
        coverage.append({
            "gene": gene, "unique_annotation_ids": len(ids),
            "ambiguous_candidate_ids": sum(not assigned[u] and any(
                gene in candidates(r[aname]) for r in by_id[u]) for u in wanted),
            "kinetics_rows": len(kr),
            "unique_ids_without_kinetics": sum(not counts[u] for u in ids),
            "duplicate_kinetics_ids": sum(counts[u] > 1 for u in ids),
            "reliable_nuclear_rows": sum(r["nuclear_reliable"].strip() == "1"
                and r["kinetics_rows_for_id"] == 1 for r in kr),
            "reliable_both_rows": sum(r["nuclear_and_cytosolic_reliable"].strip() == "1"
                and r["kinetics_rows_for_id"] == 1 for r in kr),
            "fuchs_candidate_rows": sum(r["gene"] == gene for r in fuchs),
            "nuclear_score_status": "eligible" if any(
                r["nuclear_score_status"] == "eligible" for r in kr) else "unscored",
            "cytosolic_score_status": "eligible" if any(
                r["cytosolic_score_status"] == "eligible" for r in kr) else "unscored",
            "fuchs_score_status": "eligible" if any(
                r["gene"] == gene and r["score_status"] == "eligible" for r in fuchs) else "unscored",
        })
    provenance = {
        "sources": {name: {"url": url, "sha256": hashlib.sha256(
            (args.sources / name).read_bytes()).hexdigest()} for name, url in URLS.items()},
        "annotation_rows": len(annotations), "kinetics_rows": len(kinetics),
        "kinetics_header": kh, "annotation_header": ah,
        "duplicate_kinetics_headers": [k for k, v in Counter(kh).items() if v > 1],
        "fuchs_data_rows": len(sheet_rows), "fuchs_candidate_rows": len(fuchs),
        "scoring": "No score is computed by this extractor.",
    }
    args.output.mkdir(parents=True, exist_ok=False)
    write_csv(args.output / "muller_mapping.csv",
              ["utr_id", "gene_id", "source_gene_name", "resolved_gene", "mapping_status"], mappings)
    write_csv(args.output / "muller_kinetics.csv",
              ["utr_id", "gene", "kinetics_rows_for_id", *fields,
               "nuclear_arithmetic_mean_min", "cytosolic_arithmetic_mean_min",
               "nuclear_score_status", "cytosolic_score_status", "score_status"], selected)
    write_csv(args.output / "fuchs_rates.csv",
              ["sheet", "row", "transcript", "source_name", "gene", "mapping_status", "chromosome", "start",
               "end", "strand", "velocity_kb_per_min", "confidence_interval_kb_per_min",
               "score_status"], fuchs)
    write_csv(args.output / "coverage.csv", list(coverage[0]), coverage)
    (args.output / "sources.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
