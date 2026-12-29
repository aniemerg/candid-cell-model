"""Vary LTBP1 deposition at matched surface integrin and fibronectin.
Count occupied toward receptor, LAP, LTBP1 and latent dimer balances.
Binding alone leaves the cytokine latent. No force-driven release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ltbp1 import stored
from runs.contributions.l12_avb6 import exposed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatencyContact(TransContact):
    source = (
        "Reactome 99 R-HSA-2395320, PMID 10025398 alphaVbeta6 binds "
        "TGF-beta1 latency-associated peptide. Select one accessible "
        "contact per matrix-tethered LAP dimer. Borrow l12_avb6 "
        "fibronectin 1/(U T) capture and 2 T residence. Assume receptor "
        "release before uptake, with divalent ions permissive."
    )


occupied = cell.stock(cytosol, "matrix_ltbp1_lap_tgfb1_avb6", U)
parts: tuple[Component, ...] = (LatencyContact(receptor=exposed, sites=stored, occupied=occupied),)
start: dict[Stock, Quantity] = {occupied: 0 * U}
