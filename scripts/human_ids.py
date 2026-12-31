"""Rebuild compact human cross-reference tables (HGNC, UniProt, GENCODE genes).

Evidence inputs (pinned by caller hash):
- HGNC complete set (root/"hgnc_complete_set.txt")
- GENCODE 50 genes (out/"genes.tsv.gz")
- Reviewed human UniProt 2026_04 proteins (root/"proteins.tsv.gz")
"""

from __future__ import annotations

import csv
import gzip
import io
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable

HGNC_FIELDS = [
    "hgnc_id",
    "symbol",
    "name",
    "locus_group",
    "locus_type",
    "status",
    "alias_symbol",
    "prev_symbol",
    "ensembl_gene_id",
    "uniprot_ids",
    "enzyme_id",
    "rna_central_id",
    "mane_select",
]

PROTEIN_FIELDS = [
    ("Entry", "accession"),
    ("Entry Name", "entry"),
    ("Gene Names (primary)", "symbol"),
    ("Gene Names (synonym)", "synonyms"),
    ("Protein names", "name"),
    ("Length", "length"),
    ("Protein existence", "evidence"),
    ("HGNC", "hgnc"),
    ("Ensembl", "ensembl"),
]


def _distinct(values: Iterable[str]) -> list[str]:
    """Sorted distinct non-empty values."""
    return sorted({v for v in values if v})


@contextmanager
def compressed(path: Path):
    with path.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            yield stream


def build(root: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    # 1. HGNC complete set: fields preserved verbatim for all rows.
    with (root / "hgnc_complete_set.txt").open(
        "r", newline="", encoding="utf-8"
    ) as fh:
        hgnc_rows = list(csv.DictReader(fh, delimiter="\t"))

    # 2. GENCODE 50 genes: exact joins only (HGNC id, Ensembl stable gene id).
    genes_by_hgnc: dict[str, list[str]] = defaultdict(list)
    genes_by_ensembl: dict[str, list[str]] = defaultdict(list)
    with gzip.open(out / "genes.tsv.gz", "rt", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gid = row.get("gene_id", "")
            if not gid:
                continue
            hgnc_id = row.get("hgnc_id", "")
            stable_id = row.get("gene_stable_id", "")
            if hgnc_id:
                genes_by_hgnc[hgnc_id].append(gid)
            if stable_id:
                genes_by_ensembl[stable_id].append(gid)

    # 3. hgnc.tsv.gz: HGNC fields + genes_by_hgnc, genes_by_ensembl.
    with compressed(out / "hgnc.tsv.gz") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(HGNC_FIELDS + ["genes_by_hgnc", "genes_by_ensembl"])
        for row in hgnc_rows:
            hgnc_id = row.get("hgnc_id", "")
            ensembl_id = row.get("ensembl_gene_id", "")
            writer.writerow(
                [row.get(f, "") for f in HGNC_FIELDS]
                + [
                    "|".join(_distinct(genes_by_hgnc.get(hgnc_id, []))),
                    "|".join(_distinct(genes_by_ensembl.get(ensembl_id, []))),
                ]
            )

    # 4. proteins.tsv.gz: accession -> HGNC via HGNC uniprot_ids;
    #    protein's own HGNC -> versioned gene IDs.
    hgnc_by_accession: dict[str, list[str]] = defaultdict(list)
    for row in hgnc_rows:
        hgnc_id = row.get("hgnc_id", "")
        if not hgnc_id:
            continue
        for acc in row.get("uniprot_ids", "").split("|"):
            acc = acc.strip()
            if acc:
                hgnc_by_accession[acc].append(hgnc_id)

    with gzip.open(root / "proteins.tsv.gz", "rt", newline="", encoding="utf-8") as fh:
        prot_rows = list(csv.DictReader(fh, delimiter="\t"))

    with compressed(out / "proteins.tsv.gz") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [new for _, new in PROTEIN_FIELDS] + ["hgnc_by_accession", "genes_by_hgnc"]
        )
        for row in prot_rows:
            accession = row.get("Entry", "")
            own_hgnc = row.get("HGNC", "")
            mapped_genes: list[str] = []
            for hgnc_id in own_hgnc.split(";"):
                hgnc_id = hgnc_id.strip()
                if hgnc_id:
                    mapped_genes.extend(genes_by_hgnc.get(hgnc_id, []))
            writer.writerow(
                [row.get(src, "") for src, _ in PROTEIN_FIELDS]
                + [
                    "|".join(_distinct(hgnc_by_accession.get(accession, []))),
                    "|".join(_distinct(mapped_genes)),
                ]
            )
