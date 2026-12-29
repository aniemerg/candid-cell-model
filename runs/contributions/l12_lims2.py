"""Q7Z4I7, PMID 12167643. PINCH2 binding to ILK competes with
PINCH1. Supply one LIMS2 and one free ILK instead of a preformed
l02_parvin scaffold. Compare LIMS1 complexes masked by RSU1 and
LIMS2-dependent actin bridges with fixed ILK and different LIMS2.
Include one ILK per scaffold and all subsequent parvin complexes,
including bridged and Cas-associated forms. Exclude RSU1 from LIMS2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_parvin import scaffold
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rsu1 import ilk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PinchTwoAssociation(BAF45Binding):
    source = (
        "Assume 1:1 capture at 1/(U T) to match PINCH1 at unit "
        "parvin. Allow 0.5/T release before parvin commits the "
        "scaffold. Reuse existing parvin choice and bridge kinetics."
    )


free = cell.stock(cytosol, "free_lims2", U)
parts: tuple[Component, ...] = (
    PinchTwoAssociation(scaffold=ilk, partner=free, assembled=scaffold),
    Access(pool=ilk).named("ilk_pinch_choice"),
    Access(pool=free).named("lims2_access"),
    synthesis(free, 0 * U / T, source="Optional focal adhesion LIMS2 delivery."),
    degradation(free, 0.05 / T, source="Assume free lifetime ten ILK residences."),
)
start: dict[Stock, Quantity] = {free: 0 * U}
