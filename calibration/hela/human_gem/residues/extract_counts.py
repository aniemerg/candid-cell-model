"""Build the HeLa residue count CSV from the frozen mapping and MANE 1.5."""

import argparse
import csv
import gzip
import hashlib
import io
import subprocess
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
MANIFEST = HERE.parents[1] / "data/codon_use/counts.csv.gz"
MANIFEST_SHA256 = "fd91e3cd55eb1142a6e491abc86b85aa1f7ad0783bd6c028a08a568b67bc778c"
FASTA_URL = (
    "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/"
    "MANE.GRCh38.v1.5.refseq_protein.faa.gz"
)
FASTA_SHA256 = "b12307f98481b6d8c4e17d9ecd1856ee1f64a63db6507ff7529f669e26f6f372"
RESIDUES = "ACDEFGHIKLMNPQRSTVWY"
# Each pair is the complete set of standard-code codons for that residue.
CODONS = {"N": ("AAC", "AAU"), "D": ("GAC", "GAU"),
          "H": ("CAC", "CAU"), "Y": ("UAC", "UAU")}


def checked_gzip(data, expected_sha256, label):
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected_sha256:
        raise ValueError(f"{label} SHA-256 mismatch: {digest}")
    return gzip.open(io.BytesIO(data), "rt", encoding="utf-8", newline="")


def count_proteins(fasta, wanted):
    counts_by_protein = {}
    current = None
    for line in fasta:
        if line.startswith(">"):
            protein = line[1:].split(maxsplit=1)[0]
            current = None
            if protein in wanted:
                if protein in counts_by_protein:
                    raise ValueError(f"Repeated MANE entry for {protein}")
                current = counts_by_protein[protein] = Counter()
        elif current is not None:
            current.update(line.strip())
    return counts_by_protein


def count_rows(rows, counts_by_protein):
    for row in sorted(rows, key=lambda row: row["accession"]):
        accession = row["accession"]
        protein = row["refseq_protein"]
        counts = counts_by_protein.get(protein)
        if counts is None:
            raise ValueError(f"Missing MANE entry for {accession} / {protein}")
        if counts.keys() - set(RESIDUES):
            raise ValueError(f"Nonstandard residue for {accession} / {protein}")
        length = counts.total()
        if length != int(row["translated_aa"]) or length != int(row["frozen_aa"]):
            raise ValueError(f"Length mismatch for {accession} / {protein}")
        for residue, codons in CODONS.items():
            if counts[residue] != sum(int(row[codon]) for codon in codons):
                raise ValueError(f"{residue} codon total mismatch for {accession} / {protein}")
        yield [accession, *(counts[residue] for residue in RESIDUES)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", action="store_true", help="stream the pinned NCBI file")
    source.add_argument("--fasta", type=Path, help="read a matching local RefSeq protein .faa.gz")
    args = parser.parse_args()

    with checked_gzip(MANIFEST.read_bytes(), MANIFEST_SHA256, MANIFEST.name) as stream:
        rows = [row for row in csv.DictReader(stream)
                if row["mapping"] == "refseq_exact" and row["canonical_identity"] == "yes"]
    if len(rows) != 9421 or len({row["accession"] for row in rows}) != len(rows):
        raise ValueError("Expected 9,421 distinct frozen canonical accessions")

    if args.fetch:
        fasta = subprocess.run(
            ["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "2",
             "--max-time", "120", FASTA_URL],
            check=True, stdout=subprocess.PIPE,
        ).stdout
    else:
        fasta = args.fasta.read_bytes()
    with checked_gzip(fasta, FASTA_SHA256, "MANE RefSeq protein FASTA") as stream:
        counts = count_proteins(stream, {row["refseq_protein"] for row in rows})

    output_rows = list(count_rows(rows, counts))
    with (HERE / "residue_counts.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["accession", *RESIDUES])
        writer.writerows(output_rows)
    print(f"Wrote residue counts for {len(output_rows):,} accessions")


if __name__ == "__main__":
    main()
