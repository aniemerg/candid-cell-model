"""Reactome R-HSA-5620914. Compare targeted opsin arrival at fixed
Golgi input across finite active Arf4 pulses. Selected adds one cargo
and one GTP-Arf4. Engaged additionally retains one ASAP1 dimer.
Retain the shared generic bypass. Do not infer an
absolute Arf4 requirement for ciliary delivery.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_asap1_fip3 import asap, sorted_pool
from runs.contributions.l12_spata7 import golgi
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Arf4CargoChoice(Component):
    source = (
        "R-HSA-5620918, PMID 22983554, direct rhodopsin engagement by "
        "ASAP1. PMID 19153612 vertebrate targeting. Resolve reversible "
        "dimer capture and subsequent GAP activity before stable FIP3 "
        "loading. Retain the GAP dimer on the cargo until abort or delivery. "
        "Model one round without recharging GDP-Arf4. Borrow SPATA7 "
        "capture and release rates. Assume 1 T catalytic dwell after "
        "a 1 T GAP encounter at 1 U "
        "ASAP1 and twice unit throughput for competing demands."
    )
    cargo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(selected, capacity=ceiling * selected, grant=proportional)
    gap_access = share(gap, capacity=ceiling * gap, grant=proportional)
    enzyme_access = share(engaged, capacity=ceiling * engaged, grant=proportional)
    bind = cycle(rate=association * cargo * active,
                 per_cycle=[move(1, cargo, selected), spend(1, active)])
    leave = cycle(rate=release * selected,
                  per_cycle=[move(1, selected, cargo), form(1, active)])
    recruit = cycle(rate=docking * gap * selected,
                    per_cycle=[move(1, selected, engaged), spend(1, gap)], publish_extent=True)
    undock = cycle(rate=release * engaged,
                   per_cycle=[move(1, engaged, selected), form(1, gap)])
    handoff = cycle(rate=hydrolysis * engaged,
                    per_cycle=[move(1, engaged, sorted_pool),
                               form(1, inactive), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "tgn_arf4_gtp", U)
inactive = cell.stock(cytosol, "released_arf4_gdp", U)
selected = cell.stock(cytosol, "golgi_opsin_arf4_gtp", U)
engaged = cell.stock(cytosol, "golgi_opsin_arf4_gtp_asap1_dimer", U)
parts: tuple[Component, ...] = (
    Arf4CargoChoice(cargo=golgi, active=active, selected=selected, gap=asap, engaged=engaged,
                   sorted_pool=sorted_pool, inactive=inactive, pi=phosphate_c),
    synthesis(asap, 0 * U / T, source="No ongoing dimer delivery for the optional rod cohort."),
    degradation(asap, 0.1 / T, source="Free ASAP1 borrows the TGN RAB3IP lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U, selected: 0 * U, engaged: 0 * U}
