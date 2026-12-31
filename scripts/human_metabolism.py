"""Data inventory for Human-GEM v2.2.0 (revision 142eb12).

Reads the public MAT source with ``scipy.io.loadmat(source, simplify_cells=True)["humanGEM"]``
and writes plain TSV inventories (metabolism, metabolites, stoichiometry, genes) to ``--out``.
Keep gene rules from the reconstruction as evidence for participant identity.
No activity assignments, solution, fluxes or bounds are exported. Attribute Human-GEM to SysBioChalmers, CC BY 4.0.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy.io import loadmat

SHA256_EXPECTED = "168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d"
DEFAULT_OUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"


def join_field(value) -> str:
    """Render a model string, list, or array as one TSV field ("|" joined)."""
    if value is None or (isinstance(value, (float, np.floating)) and np.isnan(value)):
        return ""
    if isinstance(value, (list, tuple, np.ndarray)):
        items = [join_field(item) for item in value]
        return "|".join(item for item in items if item)
    return str(value).strip()


def row_field(rows: list[str], index: int) -> str:
    """Index a model row, tolerating short/missing rows with an empty field."""
    if 0 <= index < len(rows):
        return join_field(rows[index])
    return ""


def exact_text(value) -> str:
    """Exact string for a sparse coefficient, preserving sign and precision."""
    if isinstance(value, np.floating):
        return repr(float(value))
    return str(value)


def write_tsv(path: Path, header: list[str], rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Inventory Human-GEM v2.2.0 (142eb12) reactions, metabolites, stoichiometry, genes."
    )
    parser.add_argument("source", type=Path, help="path to the public Human-GEM MAT source")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output directory")
    args = parser.parse_args(argv)

    payload = args.source.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    if digest != SHA256_EXPECTED:
        parser.error(f"sha256 mismatch: {digest} != {SHA256_EXPECTED}")

    model = loadmat(args.source, simplify_cells=True)["humanGEM"]
    args.out.mkdir(parents=True, exist_ok=True)

    rxns = model["rxns"]
    reaction_rows = []
    for index, reaction in enumerate(rxns):
        reaction_rows.append(
            [
                join_field(reaction),
                row_field(model["rxnNames"], index),
                row_field(model["subSystems"], index),
                row_field(model["rev"], index),
                row_field(model["grRules"], index),
                row_field(model["eccodes"], index),
                row_field(model["rxnReferences"], index),
            ]
        )
    write_tsv(
        args.out / "metabolism.tsv",
        ["reaction", "name", "subsystem", "reversible", "genes", "ec", "references"],
        reaction_rows,
    )

    mets = model["mets"]
    comps = model["metComps"]
    comp_names = model["compNames"]
    metabolite_rows = []
    for index, metabolite in enumerate(mets):
        compartment = comps[index] if index < len(comps) else None
        compartment_index = int(compartment) - 1 if compartment not in (None, "") else None
        compartment_id = row_field(model["comps"], compartment_index) if compartment_index is not None else ""
        compartment_name = (
            row_field(comp_names, compartment_index) if compartment_index is not None else ""
        )
        metabolite_rows.append(
            [
                join_field(metabolite),
                row_field(model["metNames"], index),
                compartment_id,
                compartment_name,
                row_field(model["metFormulas"], index),
                row_field(model["metCharges"], index),
            ]
        )
    write_tsv(
        args.out / "metabolites.tsv",
        ["metabolite", "name", "compartment", "compartment_name", "formula", "charge"],
        metabolite_rows,
    )

    stoich = model["S"].tocsc()
    stoich_rows = []
    for column in range(stoich.shape[1]):
        start, stop = stoich.indptr[column], stoich.indptr[column + 1]
        entries = sorted(zip(stoich.indices[start:stop], stoich.data[start:stop]))
        for row_index, coefficient in entries:
            if coefficient != 0:
                stoich_rows.append(
                    [
                        join_field(rxns[column]),
                        join_field(model["mets"][row_index]),
                        exact_text(coefficient),
                    ]
                )
    write_tsv(
        args.out / "metabolism-stoichiometry.tsv",
        ["reaction", "metabolite", "coefficient"],
        stoich_rows,
    )

    gene_rows = [
        [join_field(gene), row_field(model["geneShortNames"], index)]
        for index, gene in enumerate(model["genes"])
    ]
    write_tsv(
        args.out / "metabolism-genes.tsv",
        ["gene_stable_id", "symbol"],
        gene_rows,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
