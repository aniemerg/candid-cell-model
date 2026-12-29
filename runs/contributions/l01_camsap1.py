"""Transient minus-end tracking competes with Golgi retention.

Q5T5Y3, PMID 24706919 distinguishes CAMSAP1 tracking of growing
minus ends from CAMSAP2 suppression of growth. Select existing
noncentrosomal ends. Track the current terminal footprint only.
On growth the old and new terminal dimer exchange labels implicitly,
so polymer addition continues unmodified. Assume one occupied end
cannot simultaneously seed a CAMSAP2 patch.

At fixed end and lattice input vary CAMSAP1. Compare CAMSAP2 Golgi
attachment and GM130 availability. Add tracked to the end, CAMSAP1
and polymer balances with unit weight. No additional end generation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_camsap2 import end
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MovingMinusEnd(Component):
    source = (
        "Match CAMSAP2 unit encounter at 1 U partners. Assume transient "
        "1 T residence versus 4 T for a CAMSAP2 patch. No Golgi tether."
    )
    vacancy: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    tracker: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * vacancy * lattice * tracker,
                    per_cycle=[move(1, vacancy, occupied), spend(1, lattice), spend(1, tracker)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, vacancy), form(1, lattice), form(1, tracker)])


free = cell.stock(cytosol, "free_camsap1", U)
tracked = cell.stock(cytosol, "camsap1_tracked_end", U)
parts: tuple[Component, ...] = (
    Access(pool=end).named("noncentrosomal_minus_end_access"),
    MovingMinusEnd(vacancy=end, lattice=polymer, tracker=free, occupied=tracked),
)
start: dict[Stock, Quantity] = {free: 0 * U, tracked: 0 * U}
