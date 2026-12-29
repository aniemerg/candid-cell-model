"""Compare terminal reversal and CLASP2 occupancy as CLIP-170 varies.

Count protected interfaces as two preexisting tubulin dimers and one
CLASP1. On maturation recover one terminal and one lattice dimer and
release one phosphate. Dynactin-loaded EB1:CLIP170 is excluded from
the permissive signal as a limiting-case accessibility assumption.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_clasp2 import InterfaceProtection
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mapre1 import pair
from runs.contributions.l12_tuba1b import interface, tip, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClaspOneTip(InterfaceProtection):
    source = (
        "Q7Z460 PMID 11290329, fibroblast CLIP association and distal "
        "end stabilization. Use tip EB1:CLIP170 as local recruitment "
        "signal in dilute CLASP1 limit, 1 U half-response. Transfer "
        "CLASP2 protection with 1/(U T) capture and 0.5/T release. "
        "Omit turnover over this pulse. No scaling of hepatocyte hours."
    )


free = cell.stock(cytosol, "available_clasp1", U)
protected = cell.stock(cytosol, "clasp1_terminal_pair", U)
parts: tuple[Component, ...] = (
    ClaspOneTip(cortex=pair, free=free, exposed=interface, protected=protected,
                terminal=tip, mature=sites, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, protected: 0 * U}
