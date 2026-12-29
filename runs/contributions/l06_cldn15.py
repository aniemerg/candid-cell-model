"""Vary opposing CLDN15 pairs at fixed local monomers and TJP1.
Start without preformed channels. Two local and two opposing chains
per pore enter the existing paracellular sodium route. Channel loss
retires the whole unit. No second cell or cytosolic ion flux here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_cldn15 import channels
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StrandPairing(Component):
    source = (
        "Reactome 99 R-HSA-420019. Select homophilic CLDN15, modeled "
        "four-chain pore geometry from doi:10.1085/jgp.202213116. "
        "Assume local cis pairing first, 0.5/(U T) unordered capture, "
        "2 T lateral residence and 1 T unit-input apposition. Treat "
        "completed pores as committed until l08_cldn15 retirement."
    )
    mobile: Stock = reads_amount(U)
    lateral: Stock = reads_amount(U)
    opposite: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    align = parameter(1 / (U*T), nonnegative=True)
    join = cycle(rate=pairing * mobile * mobile, per_cycle=[spend(2, mobile), form(1, lateral)])
    separate = cycle(rate=off * lateral, per_cycle=[spend(1, lateral), form(2, mobile)])
    bridge = cycle(rate=align * lateral * opposite,
                   per_cycle=[move(1, lateral, pore), spend(1, opposite)], publish_extent=True)


mobile, lateral, opposite = (cell.stock(cytosol, name, U) for name in
                             ("surface_cldn15", "cldn15_cis_pair", "opposed_cldn15_pair"))
parts: tuple[Component, ...] = (
    Access(pool=lateral).named("cldn15_cis_access"),
    StrandPairing(mobile=mobile, lateral=lateral, opposite=opposite, pore=channels),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, lateral, opposite)}
