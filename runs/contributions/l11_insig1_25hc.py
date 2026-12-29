"""At fixed cholesterol, vary CH25H flux and compare Golgi delivery
and gp78 tagging. Count one ligand, INSIG1 and corresponding SCAP
cargo in each held pool. Only free INSIG1 is available to gp78.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ch25h import OxysterolCapture, ligand
from runs.contributions.l11_insig1 import er1, er2, insig1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InsigOneCapture(OxysterolCapture):
    source = (
        "O15503 PMID 32322062 INSIG1 oxysterol binding and SCAP retention. "
        "Borrow human INSIG2 interfacial stoichiometry PMID 33446483 and "
        "l06_ch25h effective capture 1.8/(U² T), escape 0.2/T for both "
        "isoforms. Assume fast ligand equilibration before ternary capture "
        "and negligible occupancy of isolated INSIG1. Cholesterol sensing "
        "and this route compete for the same free cargo and sites."
    )


first = cell.stock(cytosol, "insig1_25hc_srebf1_scap", U)
second = cell.stock(cytosol, "insig1_25hc_srebf2_scap", U)
parts: tuple[Component, ...] = (
    InsigOneCapture(ligand=ligand, available=insig1, mobile=er1, held=first).named("insig1_25hc_first"),
    InsigOneCapture(ligand=ligand, available=insig1, mobile=er2, held=second).named("insig1_25hc_second"),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
