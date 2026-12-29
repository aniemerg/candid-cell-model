"""PIP3 recruitment and one ARF6 hydrolysis pulse.

Q8WZ64 580898-900 (IEA). PMID 17077126 supports PIP3-dependent
ARF6 GAP activity, without RhoGAP activity. Assume access to the
l06_tek surface lipid pool and one lipid per recruited equivalent.
Conserve lipid during reversible recruitment. No inferred RhoA
turnover or specific adhesion phenotype.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArfSixReset(Component):
    source = (
        "Assume membrane-associated ARF6-GTP yields mobile GDP form "
        "plus one free phosphate. Ignore reloading over this pulse. "
        "Assume 1 T encounter at unit partner and 2 T residence."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * free * lipid,
                 per_cycle=[spend(1, free), spend(1, lipid), form(1, local)])
    leave = cycle(rate=off * local, per_cycle=[spend(1, local), form(1, free), form(1, lipid)])
    hydrolyze = cycle(rate=activity * local * active,
                      per_cycle=[move(1, active, mobile), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "free_arap2", U)
local = cell.stock(cytosol, "arap2_pip3", U)
active = cell.stock(cytosol, "surface_arf6_gtp", U)
mobile = cell.stock(cytosol, "mobile_arf6_gdp", U)
route = ArfSixReset(free=free, lipid=pip3, local=local, active=active, mobile=mobile, pi=phosphate_c)
supply = synthesis(free, 0 * U / T, source="Supply a selected free ARAP2 pulse only.")
loss = degradation(free, 0.1 / T, source="Assume 10 T mean lifetime when unbound.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


# Mobile ARF6-GDP is drawn by several exchange factors and by the
# TBC1D24 hold (l06_tbc1d24). Its one policy belongs here with the stock.
parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=free).named("cytosol_free_arap2_shared_draw"),
    SharedDraw(pool=mobile).named("cytosol_mobile_arf6_gdp_shared_draw"))
start: dict[Stock, Quantity] = {free: 0 * U, local: 0 * U, active: 1 * U, mobile: 0 * U}
