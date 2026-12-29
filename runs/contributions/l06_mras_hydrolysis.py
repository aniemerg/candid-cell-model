"""Partition the l10_mras pulse between GTP, SMP and GDP states.
Intrinsic hydrolysis competes with capture and can follow SMP release.
The pulse is preloaded, so neither spend free GTP nor release free GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mras import mras
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MrasSwitch(Component):
    source = (
        "UniProt O14807 RHEA:19669, PMID 39809765 low intrinsic MRAS "
        "GTPase activity and GTP-dependent SMP assembly. Assume free "
        "hydrolysis 50 times slower than unit-input SHOC2 capture and "
        "negligible hydrolysis during the 2 T trimer residence. Buffer "
        "water and protons. Retain membrane MRAS through the pulse."
    )
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intrinsic = parameter(0.02 / T, nonnegative=True)
    hydrolyze = cycle(rate=intrinsic * loaded,
                      per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


resting = cell.stock(cytosol, "membrane_mras_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=mras).named("mras_gtp_access"),
    MrasSwitch(loaded=mras, resting=resting, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {resting: 0 * U}
