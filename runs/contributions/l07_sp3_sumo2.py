"""PIAS1 competes for soluble SP3 using SUMO2-loaded UBC9.

Reactome R-HSA-6804468, PMID 12356736. Keep one tag per SP3.
Borrow SUMO-dependent recruitment from mouse Dhfr (PMID 18617891)
without assigning paralog selectivity. At fixed SP3, additional SUMO2
can occupy the same DHFR and CCND1 sites and divert assembled NuRD.
Track each tag through both promoters and release it only in solution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_sp3_sumo as first
from runs.contributions.l10_sumo2 import charged, free, mature, senp6
from runs.nuclear_inventory import cell, nucleus


def branch(label, donor, modifier):
    """Match SUMO1 transfer, binding and deacetylation scales.

    Use SENP6 as effective SUMO2/3 editing capacity at 1/(U T) as in
    the H4 branch. No chain extension or specific SP3 protease inferred.
    """
    tagged, cyclin, bound, held = (
        cell.stock(nucleus, key, U) for key in (
            f"{label}_sp3", f"ccnd1_promoter_h3ac_{label}_sp3",
            f"dhfr_{label}_sp3", f"dhfr_{label}_sp3_chd3_nurd",
        )
    )
    sp3 = first.sp3
    return (
        first.Sp3Transfer(ligase=first.pias1, precursor=sp3.free, productive=tagged,
                          loaded=donor, spent=free).named(f"{label}_sp3_transfer"),
        first.Sp3Editing(tagged=tagged, plain=sp3.free, sumo=modifier,
                         protease=senp6).named(f"{label}_sp3_edit"),
        sp3.CyclinSp3(free=tagged, vacant=sp3.sites.marked, bound=cyclin).named(f"{label}_sp3_ccnd1"),
        first.DhfrFootprint(scaffold=first.site, partner=tagged, assembled=bound).named(f"dhfr_{label}_sp3"),
        first.DhfrFootprint(scaffold=bound, partner=first.assembled, assembled=held).named(f"dhfr_{label}_chd3"),
        first.Deacetylation(catalyst=held, substrate=first.acetylated,
                            recovered=first.unmarked).named(f"dhfr_{label}_chd3_erase"),
        first.RemodelerAccess(pool=tagged).named(f"{label}_sp3_access"),
        first.RemodelerAccess(pool=bound).named(f"{label}_sp3_bound_access"),
    ), {s: 0 * U for s in (tagged, cyclin, bound, held)}


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = branch("sumo2", charged, mature)
