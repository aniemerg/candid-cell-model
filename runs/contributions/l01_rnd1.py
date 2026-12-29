"""Compare RhoA-GTP and ROCK2 response at fixed p190A with and without
RND1. Count free p190A and both Rnd complexes once. Each RND1 retains
its initial GTP. Only RhoA contributes a phosphate to this pulse.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l12_rnd3 import gap, route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RndOneCompetition(Component):
    source = (
        "Q92730 generic GTPase annotation is inferred. PMID 12842009 "
        "reports no intrinsic hydrolysis in the Rnd family and Rnd "
        "interaction with p190. Assume one competing RND1 per p190A, "
        "matching RND3 docking and release. Borrow twofold RND3 "
        "stimulation for RND1. l12_rnd3 retains free GAP activity and "
        "turnover. Assume stable Rnd pulses, buffered water and proton."
    )
    rnd: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    dock = cycle(rate=route.binding * available * rnd,
                 per_cycle=[move(1, available, bound), spend(1, rnd)])
    leave = cycle(rate=route.release * bound,
                  per_cycle=[move(1, bound, available), form(1, rnd)])
    reset = cycle(rate=2 * route.basal * bound * active,
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)


rnd = cell.stock(cytosol, "membrane_rnd1_gtp", U)
bound = cell.stock(cytosol, "rnd1_gtp_arhgap35", U)
parts: tuple[Component, ...] = (
    RndOneCompetition(rnd=rnd, available=gap, bound=bound, active=signal, resting=membrane, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {rnd: 0 * U, bound: 0 * U}
