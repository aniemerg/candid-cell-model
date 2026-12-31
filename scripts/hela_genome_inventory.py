"""Enumerate the frozen HeLa genome work list without loading the model."""

import ast
import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PULSE = ROOT / "calibration/hela/unified/pulse/cohorts.csv.gz"
HELA = ROOT / "runs/hela"
OUTPUT = ROOT / "docs/hela-work/genome.tsv"


def literal_table(path, name):
    """Read the two pre-existing native transcript dictionaries as data."""
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        if (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == name):
            return {gene: row[0] for gene, row in ast.literal_eval(node.value).items()}
    raise ValueError(f"Missing {name} in {path}")


def inventory():
    # Interval and output columns do not determine identity.
    genes = {}
    with gzip.open(PULSE, "rt", encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            gene = row["gene"]
            if not row["accession"]:
                continue
            item = row["accession"], int(row["length_aa"]), row["template_geometry"]
            if not gene or genes.setdefault(gene, item) != item:
                raise ValueError(f"Ambiguous cohort identity for {gene!r}")

    native = literal_table(ROOT / "runs/transcript_parameters.py", "LOCI")
    extra = literal_table(HELA / "nuclear_rna.py", "EXTRA_LOCI")
    with (HELA / "transcript_geometry.tsv").open(encoding="utf-8", newline="") as file:
        # The historical 'refseq' column also includes versioned ENST IDs.
        geometry = {row["gene"]: row["refseq"] for row in csv.DictReader(file, delimiter="\t")}

    for gene, (accession, length, template) in sorted(genes.items()):
        qtrt = gene in ("QTRT1", "QTRT2")
        if gene in extra:
            transcript, source = extra[gene], "EXTRA_LOCI"
        elif gene in native:
            transcript, source = native[gene], "LOCI"
        elif gene in geometry:
            transcript, source = geometry[gene], "geometry"
        else:
            transcript, source = "", "unresolved"
        if not qtrt and not (transcript == template or
                             (not transcript and template.startswith("effective:length-bin-"))):
            raise ValueError(f"{gene} differs from the frozen pulse template {template}")
        yield (f"G.{gene}", gene, accession, length, transcript, source, template,
               "qtrt" if qtrt else "nuclear_rna")


if __name__ == "__main__":
    rows = list(inventory())
    with OUTPUT.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(("task", "gene", "accession", "length_aa", "transcript", "source",
                         "template_geometry", "rna_owner"))
        writer.writerows(rows)
