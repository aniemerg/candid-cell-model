"""Vary AKT at matched Rab11A and Rab11B in a WDR44-positive pulse.
Compare Rab11B-MYO5A recycling and Rabin8 delivery. Include both new
pairs in the WDR44 and Rab11B-GTP balances, only stable in phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab11b import rab
from runs.contributions.l11_wdr44 import WdrSelection, free, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab11bSelection(WdrSelection):
    source = (
        "UniProt Q15907 WDR44 association, PMID 31204173. Assume a "
        "common mobile effector pool and exclusive Rab11B occupancy "
        "during motor docking. Transfer the Rab11A AKT-dependent "
        "stabilization hypothesis and illustrative 1/(U T) encounter, "
        "2 vs 4 T residence to B. Hepatocyte total copies (PMID 35579278 "
        "EV2 Tab3, 2010000 B vs 34600 WDR44) motivate limiting effector "
        "scenarios only, with unknown endosomal and GTP-loaded fractions."
    )


held = cell.stock(cytosol, "rab11b_gtp_wdr44", U)
stable = cell.stock(cytosol, "rab11b_gtp_phospho_wdr44", U)
parts: tuple[Component, ...] = (
    Rab11bSelection(rab=rab, free=free, held=held).named("rab11b_wdr44_docking"),
    Rab11bSelection(rab=rab, free=marked, held=stable, escape=0.25 / T).named("rab11b_pwdr44_docking"),
    Access(pool=marked).named("phospho_wdr44_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, stable: 0 * U}
