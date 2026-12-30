"""Extract Guo HeLa mock 32-hour CDS counts and length from pinned GEO files.

Usage: python extract_guo.py fp.txt.gz mrna.txt.gz hgnc_complete_set.txt
"""
import csv
from collections import defaultdict
import gzip
import hashlib
import io
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FP_SHA = "4d4651c5c92ac093726dcce149817395cacbccfecdbdb84fc9c424827cbfa0df"
RNA_SHA = "e45e7e01b107da9aa50f01eb23fb1eda1c8742c18545202ea4d7d00d16cdfb9b"
HGNC_SHA = "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165"


def extract(fp_path, rna_path, hgnc_path):
    for path, expected in ((fp_path, FP_SHA), (rna_path, RNA_SHA), (hgnc_path, HGNC_SHA)):
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != expected:
            raise ValueError("Source checksum mismatch: " + path)
    approved, aliases = set(), defaultdict(set)
    with open(hgnc_path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] != "Approved":
                continue
            symbol = r["symbol"]
            approved.add(symbol)
            for field in ("prev_symbol", "alias_symbol"):
                for alias in r[field].split("|"):
                    if alias:
                        aliases[alias].add(symbol)

    def resolve(s):
        if s in approved:
            return s
        return next(iter(aliases[s])) if len(aliases[s]) == 1 else ""

    def read_source(path):
        with gzip.open(path, "rt", newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        result = {r["RefSeq_Accession"]: r for r in rows}
        if len(result) != len(rows):
            raise ValueError("Duplicate source accession")
        return result

    fp, rna = read_source(fp_path), read_source(rna_path)
    if fp.keys() != rna.keys():
        raise ValueError("Source accession mismatch")
    rows = []
    for acc in sorted(fp):
        p, m = fp[acc], rna[acc]
        if (p["Gene_Name"], p["Feature_Length"]) != (m["Gene_Name"], m["Feature_Length"]):
            raise ValueError("Source feature mismatch")
        rows.append(dict(refseq=acc, source_gene=p["Gene_Name"], gene=resolve(p["Gene_Name"]),
                         cds_nt=p["Feature_Length"], rpf_count=p["Read_Count"],
                         rna_count=m["Read_Count"], rpf_rpkm=p["Expression_Level_(rpkM)"],
                         rna_rpkm=m["Expression_Level_(rpkM)"],
                         rpf_library=p["Total_Mapped_Reads"], rna_library=m["Total_Mapped_Reads"]))
    with (HERE / "guo_mock_counts.csv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    extract(*sys.argv[1:])
