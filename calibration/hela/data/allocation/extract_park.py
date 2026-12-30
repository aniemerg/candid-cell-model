"""Extract asynchronous HeLa counts from Park et al. GSE79664.

Usage: python extract_park.py GSE79664_Count.txt.gz hgnc_complete_set.txt
The synchronized conditions are deliberately omitted.
"""
import csv
from collections import defaultdict
import gzip
import hashlib
import io
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
COUNT_SHA = "900609c94edb02bbe745771c07c71d965e87dd3425ff59629516a85a28508ce8"
HGNC_SHA = "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165"


def extract(count_path, hgnc_path):
    for path, expected in ((count_path, COUNT_SHA), (hgnc_path, HGNC_SHA)):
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

    with gzip.open(count_path, "rt", newline="", encoding="utf-8") as f:
        records = []
        for r in csv.DictReader(f, delimiter="\t"):
            records.append(dict(refseq=r["RefSeq"], source_symbol=r["GeneName"],
                                gene=resolve(r["GeneName"]), orf_nt=r["ORFLen"],
                                rpf_rep1=r["Async_1_RPF_Count"], rpf_rep2=r["Async_2_RPF_Count"],
                                rna_rep1=r["Async_1_RNA_Count"], rna_rep2=r["Async_2_RNA_Count"]))
    with (HERE / "park_async_counts.csv.gz").open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as out:
                w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(records)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    extract(*sys.argv[1:])
