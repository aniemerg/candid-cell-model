"""Lens fiber pulse of already processed BFSP1 tail. Compare water
redistribution at high calcium and equal AQP0 across fragment amounts.
Count each bound pore once in channel and fragment totals. Use the
same osmotic driving terms in both directions to preserve water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_aqp0 import active, route, water
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LensTail(Component):
    source = (
        "PMC6713518, human lens membrane fragments and Xenopus oocyte "
        "swelling. Select the myristoylation-competent C-terminal "
        "fragment associated with high Ca-insensitive permeability. "
        "Assume reversible association with one effective pore equivalent "
        "rather than assigning tetramer stoichiometry. Assume 1 T capture "
        "at unit input, 4 T residence and protection while associated. "
        "Borrow maximal l08_aqp0 mobility for this limiting state."
    )
    fragment: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pore, capacity=limit * pore, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * fragment * pore,
                 per_cycle=[move(1, pore, bound), spend(1, fragment)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, pore), form(1, fragment)])
    inward = flow(source=wo, target=wi, rate=route.mobility * bound * wo * (ni + ki + ci))
    outward = flow(source=wi, target=wo, rate=route.mobility * bound * wi * (no + ko + co))


fragment = cell.stock(cytosol, "lens_bfsp1_tail", U)
bound = cell.stock(cytosol, "bfsp1_tail_aqp0", U)
parts: tuple[Component, ...] = (
    LensTail(fragment=fragment, pore=active, bound=bound, wi=water.inside, wo=water.outside,
             ni=water.sodium_in, no=water.sodium_out, ki=water.potassium_in, ko=water.potassium_out,
             ci=water.chloride_in, co=water.chloride_out),
)
start: dict[Stock, Quantity] = {fragment: 0 * U, bound: 0 * U}
