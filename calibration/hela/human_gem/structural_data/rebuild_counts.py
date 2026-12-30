"""Rebuild aggregate human rRNA and mitochondrial protein compositions."""

from collections import Counter
import csv
import gzip
from pathlib import Path
import sys
from urllib.parse import urlencode
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[1] / "frozen"
RRNA = {
    "18S": "NR_003286.4",
    "28S": "NR_003287.4",
    "5.8S": "NR_003285.3",
    "5S": "NR_023363.1",
}
BASES = "ACGU"
RESIDUES = "ACDEFGHIKLMNPQRSTVWY"


def fasta(url, params):
    """Read a small public reference FASTA response into memory."""
    with urlopen(f"{url}?{urlencode(params)}", timeout=25) as response:
        release = response.headers.get("x-uniprot-release")
        records = response.read().decode("utf-8").strip()
    if not records.startswith(">"):
        raise ValueError("Reference response did not contain FASTA records.")
    result = []
    for record in records[1:].split("\n>"):
        header, *lines = record.splitlines()
        result.append((header, "".join(lines).upper()))
    return result, release


def rrna_rows():
    records, _ = fasta(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
        {
            "db": "nuccore",
            "id": ",".join(RRNA.values()),
            "rettype": "fasta",
            "retmode": "text",
        },
    )
    sequences = {
        header.split()[0]: sequence
        for header, sequence in records
        if "Homo sapiens" in header
    }
    rows = []
    for species, accession in RRNA.items():
        sequence = sequences.get(accession, "").replace("T", "U")
        if not sequence or set(sequence).difference(BASES):
            raise ValueError(f"Missing or ambiguous human rRNA {accession}.")
        counts = Counter(sequence)
        rows.append((species, accession, *(counts[base] for base in BASES)))
    return rows


def mitochondrial_rows():
    with gzip.open(FROZEN / "turnover/maintenance.csv.gz", "rt", newline="") as stream:
        genes = {
            row["accession"]: row["gene"]
            for row in csv.DictReader(stream)
            if row["gene"].startswith("MT-")
        }
    with gzip.open(FROZEN / "abundance/copies.csv.gz", "rt", newline="") as stream:
        lengths = {
            row["accession"]: int(row["aa"])
            for row in csv.DictReader(stream)
            if row["accession"] in genes
        }
    if not genes:
        raise ValueError("Missing mitochondrial-genome products in maintenance data.")

    accessions = sorted(genes)
    query = " OR ".join(f"accession:{accession}" for accession in accessions)
    records, release = fasta(
        "https://rest.uniprot.org/uniprotkb/search",
        {"query": f"reviewed:true AND organism_id:9606 AND ({query})",
         "format": "fasta", "size": len(accessions)},
    )
    reviewed = {}
    for header, sequence in records:
        fields = header.split()[0].split("|")
        if len(fields) == 3 and fields[0] == "sp" and "OX=9606" in header.split():
            reviewed[fields[1]] = (header.split(), sequence)

    print(f"UniProt release {release}", file=sys.stderr)
    rows = []
    for accession in accessions:
        metadata, sequence = reviewed.get(accession, ((), ""))
        gene = genes[accession]
        if (
            not sequence
            or f"GN={gene}" not in metadata
            or len(sequence) != lengths.get(accession)
            or set(sequence).difference(RESIDUES)
        ):
            print(f"{accession} {gene}: unresolved or length mismatch", file=sys.stderr)
            rows.append((accession, *("" for _ in RESIDUES)))
            continue
        version = next((item for item in metadata if item.startswith("SV=")), "")
        print(f"{accession} {gene}: {len(sequence)} residues {version}", file=sys.stderr)
        counts = Counter(sequence)
        rows.append((accession, *(counts[residue] for residue in RESIDUES)))
    return rows


def write_csv(filename, header, rows):
    with (HERE / filename).open("w", newline="") as stream:
        output = csv.writer(stream, lineterminator="\n")
        output.writerow(header)
        output.writerows(rows)


if __name__ == "__main__":
    rna = rrna_rows()
    proteins = mitochondrial_rows()
    write_csv("rrna_counts.csv", ("species", "accession", *BASES), rna)
    write_csv("mitochondrial_counts.csv", ("accession", *RESIDUES), proteins)
