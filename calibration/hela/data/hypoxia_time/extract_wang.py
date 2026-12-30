"""Extract GSE141941 whole-RNA FPKM for a supplied gene/Ensembl list.

Usage: python extract_wang.py processed.xlsx targets.csv output.csv
Requires openpyxl. No pseudocount is applied to fold changes.
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import openpyxl

workbook, targets, output = map(Path, sys.argv[1:4])
with targets.open() as f:
    requested = list(csv.DictReader(f))
book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
rows = book["FPKM"].iter_rows(values_only=True)
header = next(rows)
expected = ("#Gene ID", "normoxia_FPKM", "hypoxia6h_FPKM",
            "hypoxia12h_FPKM", "hypoxia24h_FPKM")
if tuple(header) != expected:
    raise ValueError(f"Unexpected columns {header}")
by_gene = defaultdict(list)
for row in rows:
    match = re.fullmatch(r"(ENSG\d+)(?:\.\d+)?(?:_\d+)?", str(row[0]))
    if match:
        by_gene[match[1]].append(row)
fields = ["gene", "ensembl", "source_gene_id", "normoxia_fpkm",
          "hypoxia6h_fpkm", "hypoxia12h_fpkm", "hypoxia24h_fpkm",
          "fold6h", "fold12h", "fold24h", "mapping_status"]
with output.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    for target in requested:
        matches = by_gene.get(target["ensembl"], [])
        record = {"gene": target["gene"], "ensembl": target["ensembl"],
                  "mapping_status": "unique" if len(matches) == 1 else
                      "missing" if not matches else "ambiguous"}
        if len(matches) == 1:
            ident, norm, *hyp = matches[0]
            record["source_gene_id"] = ident
            record["normoxia_fpkm"] = norm
            for hour, val in zip((6, 12, 24), hyp):
                record[f"hypoxia{hour}h_fpkm"] = val
                if isinstance(norm, (int, float)) and norm > 0 and isinstance(val, (int, float)):
                    record[f"fold{hour}h"] = val / norm
        writer.writerow(record)
