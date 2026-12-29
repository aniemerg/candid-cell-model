"""Interpret the optional adhesion dimer as ACTN1. At matched dimer
vary syndecan-4 and compare PARVB recruitment and PIX occupancy.
Count one SDC4 and two ACTN1 chains in tethered and anchored forms,
two additional filament equivalents only in the tether.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_parvb_actinin import AffixinRecruitment, AdhesionBridges, dimer, filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanActinin(AffixinRecruitment):
    source = (
        "R-HSA-2731149 PMID 12493766 focal adhesion and binding "
        "assays support integrin-independent recruitment. Assume one "
        "accessible SDC4 tail per ACTN1 dimer. Borrow affixin 1/(U T) "
        "docking, 4 T residence and 2/T allocation. Assume retained "
        "actin binding with two sites as in l01_parvb_actinin."
    )


tail, anchored, tether = (cell.stock(cytosol, name, U) for name in (
    "surface_sdc4_tail", "sdc4_actn1", "sdc4_actn1_actb_pair",
))
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("adhesion_actinin_dimer_access"),
    SyndecanActinin(scaffold=tail, dimer=dimer, anchored=anchored),
    AdhesionBridges(mobile=anchored, polymer=filament, bridges=tether).named("sdc4_actinin_bridge"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, anchored, tether)}
