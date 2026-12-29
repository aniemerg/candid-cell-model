"""PMID 11731446 maps TNC competition to FNIII13, the syndecan-4
contact in HepII. Use only extracellular competition in a mixed
matrix. No direct activation of SDC4 by TNC. Select patches with one
accessible HepII site per l02_tnc_fn1 footprint. A masked patch
becomes eligible only upon release by the existing masking reaction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tnc_fn1 import vacant
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l06_sdc4_actn1 import tail, dimer, filament, SyndecanActinin, AdhesionBridges
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepIIContact(MatrixContact):
    source = (
        "Match TNC 1/(U T) encounter and 2 T residence. Assume "
        "ACTN1 remains accessible and must release before detachment."
    )


occupied, anchored, tether = states = tuple(cell.stock(cytosol, label, U) for label in (
    "matrix_fn_hepii_sdc4", "fn_sdc4_actn1", "fn_sdc4_actn1_actb_pair",
))
parts: tuple[Component, ...] = (
    HepIIContact(receptor=tail, matrix=vacant, bound=occupied),
    SyndecanActinin(scaffold=occupied, dimer=dimer, anchored=anchored).named("fn_sdc4_actinin"),
    AdhesionBridges(mobile=anchored, polymer=filament, bridges=tether).named("fn_sdc4_actin"),
)
# Compare matrix-linked actin at fixed SDC4 and variable TNC.
# Each state contains one FN patch and SDC4, the last two one
# ACTN1 dimer each, and tether alone two filament equivalents.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
