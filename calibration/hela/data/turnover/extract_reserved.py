"""Extract independent study tables without shipping vendor workbooks.

Requires xlrd and openpyxl. Usage
  python extract_reserved.py /path/to/srep01827-s2.xls /path/to/mmc7.xlsx
Uses the committed reviewed-human UniProt cross-reference mapping.
"""
import csv
import hashlib
import re
import sys
from pathlib import Path

import openpyxl
import xlrd

HERE = Path(__file__).resolve().parent


def check(path, sha):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError("Unexpected source SHA-256")


def write(name, rows):
    rows = iter(rows)
    first = next(rows)
    with (HERE / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
        w.writeheader()
        w.writerow(first)
        w.writerows(rows)


def main():
    six, mito = sys.argv[1:]
    check(six, "3bb34f33aa6b7c6d2a0351115c9851ac448ed8b944fc6ec2fb228c0497961084")
    check(mito, "29427d8dc58bbd7d3669d085d93090c97bafa5256b2936039011e10ba8628fda")
    mapping = {}
    with (HERE / "sixplex_refseq_map.csv").open() as f:
        for r in csv.DictReader(f):
            mapping.setdefault(r["refseq"], set()).add(r["accession"])
    s = xlrd.open_workbook(six).sheet_by_name("S4-Protein")
    rows = []
    for i in range(1, s.nrows):
        r = s.row_values(i)
        ids = sorted(set(re.findall(r"NP_\d+", str(r[0]))))
        hits = set().union(*(mapping.get(a, set()) for a in ids))
        complete = bool(ids) and all(a in mapping for a in ids)
        accession = next(iter(hits)) if complete and len(hits) == 1 else ""
        rows.append(dict(source_refseq=";".join(ids), accession=accession,
                         mapping_status="unique" if accession else "unresolved_or_ambiguous",
                         ria0=r[14], ria_inf=r[15], loss_h_inv=r[16],
                         correlation=r[17], published_half_h=r[18]))
    write("sixplex_reserved.csv", rows)
    s = openpyxl.load_workbook(mito, read_only=True, data_only=True)["(A) MitoCoP Dynamics HeLa"]
    rows = []
    for r in s.iter_rows(min_row=2, values_only=True):
        ids = sorted(set(str(r[3] or "").split(";")) - {""})
        bases = {x.split("-")[0] for x in ids}
        accession = next(iter(bases)) if len(bases) == 1 else ""
        rows.append(dict(source_group=r[1], simplified_group=r[3], gene=r[4], accession=accession,
                         mapping_status="unique" if accession else "unresolved_or_ambiguous",
                         published_half_h=r[8], degradation_label_h_inv=r[11],
                         synthesis_label_h_inv=r[15]))
    write("mito_reserved.csv", rows)


if __name__ == "__main__":
    main()
