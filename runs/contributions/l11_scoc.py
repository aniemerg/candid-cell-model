"""Test the effect of reversible SCOC occupancy on TGN effector choice.

At equal ARFRP1 pulse compare doubly occupied ARFIP2 and golgin-245
capture. Count two SCOC chains per dimer and one ARL1 per occupied
dimer. No downstream activity is assigned to the SCOC complex itself.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_arfrp1 import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShortCoil(Component):
    source = (
        "R-HSA-6814096 PMID 11303027 affinity and Golgi localization "
        "of SCOC with active ARL1. PMID 24098481 human coiled-coil "
        "dimer structure. Assume one accessible ARL1 site per dimer, "
        "excluding FEZ1-associated SCOC. Borrow golgin-245 encounter "
        "and 2 T residence for both contacts. Assume 2/T dimer access "
        "and stable ARL1 supply over this short pulse."
    )
    monomer: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arl1: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=limit * free, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=association * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, free)])
    split = cycle(rate=release * free, per_cycle=[spend(1, free), form(2, monomer)])
    bind = cycle(rate=association * free * arl1,
                 per_cycle=[move(1, free, bound), spend(1, arl1)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, free), form(1, arl1)])


monomer, free, bound = (
    cell.stock(cytosol, name, U) for name in ("scoc_chain", "free_scoc_dimer", "tgn_scoc_arl1")
)
parts: tuple[Component, ...] = (ShortCoil(monomer=monomer, free=free, bound=bound, arl1=local),)
start: dict[Stock, Quantity] = {monomer: 0 * U, free: 0 * U, bound: 0 * U}
