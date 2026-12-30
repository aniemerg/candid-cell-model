"""Extract ENCODE ENCSR000CPR GRCh38 V29 gene TPMs after forecast freeze.

Usage: python extract_encode.py ENCFF068HUH.tsv ENCFF217SNF.tsv
Sources and interpretation are in README.md.
"""
import csv
import hashlib
from pathlib import Path
import sys

from extract import write

HERE = Path(__file__).resolve().parent
SHA = ("2a6424f79416f23ce4b7cb0a32c7ef87d72a84ae252be3e2ed66b0fd5c28f1ce",
       "85343e8bc54d401c049dbe0f10d279d5fd3ed9d4aaa6a59dcff6cae842bf8996")


def extract(paths):
    samples = []
    for path, sha in zip(paths, SHA):
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
            raise ValueError("Unexpected ENCODE source checksum")
        with open(path, newline="", encoding="utf-8") as f:
            sample = {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")
                      if r["gene_id"].startswith("ENSG")}
        samples.append(sample)
    if samples[0].keys() != samples[1].keys():
        raise ValueError("Replicate gene sets differ")
    rows = (dict(gene_id=gene, tpm_rep1=samples[0][gene]["TPM"],
                 tpm_rep2=samples[1][gene]["TPM"],
                 expected_count_rep1=samples[0][gene]["expected_count"],
                 expected_count_rep2=samples[1][gene]["expected_count"])
            for gene in sorted(samples[0]))
    write("encode_hela_s3_gene_tpm.csv.gz",
          ["gene_id", "tpm_rep1", "tpm_rep2", "expected_count_rep1", "expected_count_rep2"], rows)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    extract(sys.argv[1:])
