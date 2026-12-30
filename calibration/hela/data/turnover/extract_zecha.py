"""Extract gene/protein-group turnover from the pinned HumanTransProt RDS.

Requires rdata, pandas and numpy. Usage: python extract_zecha.py /path/to/KusterProteinHalfLife.rds
The source is an author-processed subset of Zecha et al. See README.md.
"""
import csv
import hashlib
import math
import sys
from pathlib import Path

import pandas as pd
import rdata

SHA256 = "58f81f1e876d69c60db35b8991a92c045d6460954297e27d5e185e439f492d40"
TARGETS = {
    "QTRT1": ("Q9BXR0", ("QTRT1",)),
    "QTRT2": ("Q9H974", ("QTRT2", "QTRTD1")),
    "SLC35F2": ("Q8IXU6", ("SLC35F2",)),
    "QNG1": ("Q5T6V5", ("QNG1", "C9orf64")),
    "QTMAN": ("Q4AE62", ("QTMAN", "GTDC1")),
    "QTGAL": ("Q67FW5", ("QTGAL", "B3GNT8")),
    "PFKP": ("Q01813", ("PFKP",)),
    "LDHA": ("P00338", ("LDHA",)),
    "HK2": ("P52789", ("HK2",)),
    "SLC2A1": ("P11166", ("SLC2A1",)),
    "ACTB": ("P60709", ("ACTB",)),
    "ALDH2": ("P05091", ("ALDH2",)),
}


def number(value):
    try:
        n = float(value)
    except (TypeError, ValueError):
        return None
    return n if math.isfinite(n) and n > 0 else None


def fmt(value):
    return "" if value is None else format(value, ".10g")


def main():
    source = Path(sys.argv[1])
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected source SHA-256")
    frame = rdata.read_rds(source)
    cols = ["GeneName", "UniProtID", "UniProtID_T", "K", "k", "T50"]
    frame = frame[cols].dropna(subset=["GeneName", "UniProtID"]).drop_duplicates()
    rows = []
    for _, record in frame.iterrows():
        group = str(record["UniProtID_T"])
        accessions = {s.split("-")[0] for s in group.split(";")}
        apparent = number(record["K"])
        intrinsic = number(record["k"])
        t50 = number(record["T50"])
        rows.append({
            "source_gene_symbol": str(record["GeneName"]),
            "uniprot_accession": str(record["UniProtID"]),
            "source_protein_group": group,
            "multiple_base_accessions": "true" if len(accessions) > 1 else "false",
            "source_K_h_inv": fmt(apparent),
            "source_T50_h": fmt(t50),
            "intrinsic_degradation_h_inv": fmt(intrinsic),
            "intrinsic_half_life_h": fmt(math.log(2) / intrinsic if intrinsic else None),
        })
    rows.sort(key=lambda r: (r["source_gene_symbol"], r["uniprot_accession"], r["source_protein_group"]))
    out = Path(__file__).resolve().parent
    fields = list(rows[0])
    with (out / "zecha_hela_turnover.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (out / "target_coverage.csv").open("w", newline="") as f:
        fields = ["gene_symbol", "uniprot_accession", "coverage", "source_gene_symbol",
                  "source_protein_group", "source_T50_h", "intrinsic_degradation_h_inv",
                  "intrinsic_half_life_h"]
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for gene, (accession, aliases) in TARGETS.items():
            matches = [r for r in rows if r["uniprot_accession"] == accession
                       and r["source_gene_symbol"] in aliases]
            if not matches:
                writer.writerow({"gene_symbol": gene, "uniprot_accession": accession,
                                 "coverage": "not_in_processed_table"})
            for r in matches:
                writer.writerow({"gene_symbol": gene, "uniprot_accession": accession,
                                 "coverage": "finite_intrinsic" if r["intrinsic_degradation_h_inv"] else "no_finite_intrinsic",
                                 **{k: r[k] for k in fields[3:]}})


if __name__ == "__main__":
    main()
