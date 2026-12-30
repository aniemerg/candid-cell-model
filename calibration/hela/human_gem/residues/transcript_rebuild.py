"""Build mature HeLa mRNA base counts from representative MANE 1.5 transcripts."""

import argparse
import csv
import subprocess
from pathlib import Path

from extract_counts import CODONS, HERE, MANIFEST, MANIFEST_SHA256, checked_gzip
from extract_counts import count_proteins as count_fasta_records


FASTA_URL = (
    "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/"
    "MANE.GRCh38.v1.5.refseq_rna.fna.gz"
)
FASTA_SHA256 = "7280512e57fd8599ab4e3a4a2e809b7f1780c3b9e30a8ca78ca937a7d8dee98c"
BASES = "ACGU"


def aggregate_rows(rows, counts_by_transcript):
    known_codons = [codon for pair in CODONS.values() for codon in pair]
    for row in sorted(rows, key=lambda row: row["accession"]):
        accession = row["accession"]
        transcript = row["mane_transcript"]
        counts = counts_by_transcript.get(transcript)
        if counts is None:
            raise ValueError(f"Missing MANE transcript for {accession} / {transcript}")
        if counts.keys() - set(BASES):
            raise ValueError(f"Ambiguous base for {accession} / {transcript}")
        if counts.total() < int(row["cds_nt_including_stop"]):
            raise ValueError(f"Transcript shorter than CDS for {accession} / {transcript}")
        for base in BASES:
            known = sum(int(row[codon]) * codon.count(base) for codon in known_codons)
            if counts[base] < known:
                raise ValueError(f"Transcript has fewer {base} than the CDS for {accession} / {transcript}")
        yield [accession, *(counts[base] for base in BASES)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", action="store_true", help="stream the pinned NCBI file")
    source.add_argument("--fasta", type=Path, help="read the matching local RefSeq RNA .fna.gz")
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
    with checked_gzip(fasta, FASTA_SHA256, "MANE RefSeq RNA FASTA") as stream:
        # RefSeq represents RNA in the DNA alphabet. Leave FASTA IDs intact.
        rna = (line if line.startswith(">") else line.upper().replace("T", "U") for line in stream)
        counts = count_fasta_records(rna, {row["mane_transcript"] for row in rows})

    output_rows = list(aggregate_rows(rows, counts))
    with (HERE / "transcript_counts.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["accession", *BASES])
        writer.writerows(output_rows)
    print(f"Wrote mature RNA counts for {len(output_rows):,} accessions")


if __name__ == "__main__":
    main()
