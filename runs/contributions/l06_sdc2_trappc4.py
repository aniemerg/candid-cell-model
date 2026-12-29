"""At fixed SDC2 compare CASK and LIN7A occupancy and downstream
KIF17 deliveries with a finite accessible TRAPPC4 pulse. One of
each partner per contact. No change to assembled TRAPP is implied.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc2 import DendriticAnchor, tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SynbindinContact(DendriticAnchor):
    source = (
        "R-HSA-2750177 PMID 11018053 synbindin binding to syndecan-2 "
        "and colocalization in cultured hippocampal neurons. Transfer "
        "to human dendritic contacts. Assume tail occupancy competes "
        "with CASK, borrowing 1 T unit-input encounter and 4 T "
        "residence. No conversion from hepatocyte abundance."
    )


free = cell.stock(cytosol, "dendritic_trappc4", U)
bound = cell.stock(cytosol, "sdc2_trappc4", U)
parts: tuple[Component, ...] = (SynbindinContact(core=tail, partner=free, bound=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
