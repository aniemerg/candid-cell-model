"""Optional endophilin association on EPN3-coated pits.

A coated pit remains in l11_epn3 until it recruits an endophilin pair.
Occupied pits still retain their EPN3, lipid and clathrin. Include them
in each of those balances. Return the intact coat before its usual release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_epn3 import coated
from runs.expression_inventory import cytosol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class EndophilinCapture(Component):
    source = (
        "Q99963 rows 644442 and 644448 IPI with Q99961. Assume one "
        "SH3GL3 and one SH3GL1 per available pair. PMC3030234 supports "
        "dimeric endophilin A2 assembly on membrane scaffolds. Extrapolate "
        "to this mixed pair. Use coated pits as candidate curved sites "
        "and vary competent fraction without modeling geometry. "
        "Hypothesize delayed coat release while occupied. Borrow EPN3 "
        "unit-input encounter and departure scales for reversible binding."
    )
    a3: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    competent = parameter(0.5, within=(0, 1))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(sites, capacity=ceiling * sites, grant=proportional)
    # Pairing here and SH3D19 capture in l12b_sh3d19_sh3gl1 both draw on free SH3GL1.
    a2_access = share(a2, capacity=ceiling * a2, grant=proportional)
    associate = cycle(
        rate=binding * a3 * a2, per_cycle=[spend(1, a3), spend(1, a2), form(1, pair)],
    )
    separate = cycle(
        rate=release * pair, per_cycle=[spend(1, pair), form(1, a3), form(1, a2)],
    )
    recruit = cycle(
        rate=binding * competent * pair * sites,
        per_cycle=[move(1, sites, occupied), spend(1, pair)], publish_extent=True,
    )
    depart = cycle(
        rate=release * occupied, per_cycle=[move(1, occupied, sites), form(1, pair)],
    )


a3 = cell.stock(cytosol, "free_sh3gl3", U)
a2 = cell.stock(cytosol, "free_sh3gl1", U)
pair = cell.stock(cytosol, "sh3gl3_sh3gl1", U)
occupied = cell.stock(cytosol, "endophilin_bound_epn3_coat", U)
capture = EndophilinCapture(a3=a3, a2=a2, pair=pair, sites=coated, occupied=occupied)
# Free SH3GL3 is now drawn by this capture and by the ARC complex of
# l04b_arc_endocytosis, so its one policy sits here with the declaration.
parts: tuple[Component, ...] = (capture, Access(pool=a3).named("free_sh3gl3_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (a3, a2, pair, occupied)}
