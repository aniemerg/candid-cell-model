"""Extract whole-lysate SILAC ratios from Chachami et al. supplement.

Usage: python extract_chachami.py mmc1.zip ../hypoxia/rna_24h.csv
Requires openpyxl. All IP-eluate columns are ignored.
"""
import csv
import io
import math
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import openpyxl

archive, gene_file = map(Path, sys.argv[1:3])
outdir = Path(__file__).resolve().parent
with gene_file.open() as f:
    genes = {r["gene"] for r in csv.DictReader(f)}

with zipfile.ZipFile(archive) as z:
    books = {}
    for tag in ("300370", "300371"):
        name = next(n for n in z.namelist() if tag in n and n.endswith(".xlsx"))
        books[tag] = openpyxl.load_workbook(io.BytesIO(z.read(name)),
                                           read_only=True, data_only=True)
    observations = []
    for tag, sheet, suffix, invert in [
        ("300370", "L1 INPUT analysis", "", False),
        ("300371", "proteinGroups", " L3", True),
    ]:
        rows = books[tag][sheet].iter_rows(values_only=True)
        next(rows)
        header = next(rows)
        found = defaultdict(list)
        for row in rows:
            r = dict(zip(header, row))
            gene = r.get("Gene names")
            if gene not in genes or r.get("Reverse") or r.get("Contaminant"):
                continue
            raw = r.get("Ratio H/L" + suffix)
            norm = r.get("Ratio H/L normalized" + suffix)
            count = r.get("Ratio H/L count" + suffix)
            if not isinstance(norm, (float, int)) or not math.isfinite(norm) or norm <= 0:
                continue
            if not isinstance(count, (float, int)) or count <= 0:
                continue
            found[gene].append({
                "protein_ids": r.get("Protein IDs"),
                "raw_hypoxia_normoxia": (1 / raw if invert else raw)
                    if isinstance(raw, (float, int)) and raw > 0 else "",
                "normalized_hypoxia_normoxia": 1 / norm if invert else norm,
                "ratio_count": count,
                "ratio_variability_pct": r.get("Ratio H/L variability [%]" + suffix),
                "unique_peptides": r.get("Unique peptides" + suffix),
                "pep": r.get("PEP"),
            })
        observations.append(found)

fields = ["gene", "input1_protein_ids", "input2_protein_ids",
          "input1_raw_hypoxia_normoxia", "input2_raw_hypoxia_normoxia",
          "input1_normalized_hypoxia_normoxia", "input2_normalized_hypoxia_normoxia",
          "normalized_geometric_mean", "input1_ratio_count", "input2_ratio_count",
          "input1_ratio_variability_pct", "input2_ratio_variability_pct",
          "input1_unique_peptides", "input2_unique_peptides", "input1_pep", "input2_pep"]
with (outdir / "chachami_lysate.csv").open("w", newline="") as f, \
     (outdir / "chachami_coverage.csv").open("w", newline="") as c:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    coverage = csv.writer(c)
    coverage.writerow(["gene", "input1_eligible_groups", "input2_eligible_groups"])
    for gene in sorted(genes):
        a, b = (obs.get(gene, []) for obs in observations)
        coverage.writerow([gene, len(a), len(b)])
        if len(a) > 1 or len(b) > 1 or not (a or b):
            continue
        record = {"gene": gene}
        if a and b:
            record["normalized_geometric_mean"] = math.sqrt(
                a[0]["normalized_hypoxia_normoxia"] * b[0]["normalized_hypoxia_normoxia"])
        for i, group in enumerate((a, b), 1):
            if group:
                for key, val in group[0].items():
                    record[f"input{i}_{key}"] = val
        writer.writerow(record)
