"""Allocate IFT74 cargo to new motile doublets before motor docking.

Compare CCDC39 ruler engagement, DNAAF19 registration and central pair
growth at fixed tubulin delivery with and without new outer positions.
Count tubulin once in the completed doublet. Its two types of external
docking capacity are parallel observations of the same polymer. Do not
also preload those capacities for this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import cargo
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ccdc39 import slots
from runs.contributions.l12_dnaaf19 import vacant
from runs.nuclear_inventory import cell


class DoubletGrowth(Component):
    source = (
        "R-HSA-9993504 and PMC10994176. Normalize one delivered segment "
        "allotment as one 13-protofilament singlet over a 96 nm repeat "
        "for this pulse. Add 10/13 for the incomplete B tubule. One ruler "
        "slot and four 24 nm outer-arm registers per completed repeat. "
        "Assume supplied extension positions, stable polymer, permissive "
        "inner protein availability and ordered effective A then B growth. "
        "Borrow l12_spag16 0.5/T at unit tubulin for each stage."
    )
    position: Stock = reads_amount(U)
    tubulin: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ruler: Stock = reads_amount(U)
    registers: Stock = reads_amount(U)
    growth = parameter(0.5 / (U * T), nonnegative=True)
    close = parameter(0.5 / (U * T), nonnegative=True)
    extend = cycle(rate=growth * position * tubulin,
                   per_cycle=[move(1, position, first), spend(1, tubulin)])
    complete_b = cycle(
        rate=close * first * tubulin,
        per_cycle=[move(1, first, complete), spend(10 / 13, tubulin), form(1, ruler), form(4, registers)],
        publish_extent=True,
    )


positions = cell.stock(cilium, "outer_doublet_growth_positions", U)
first = cell.stock(cilium, "outer_doublet_a_segment", U)
complete = cell.stock(cilium, "outer_doublet_ab_segment", U)
route = DoubletGrowth(position=positions, tubulin=cargo, first=first, complete=complete,
                      ruler=slots, registers=vacant)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {positions: 0 * U, first: 0 * U, complete: 0 * U}
