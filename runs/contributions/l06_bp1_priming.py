"""Compare MAP1B starts and eIF4G3 recruitment at equal cap input.
Count cap-bound 4E-BP1 through zero, one, two and three phosphates.
Each onward transfer uses one ATP. Only l05_4ebp1 owns final release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_4ebp1 as bp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyCapPriming(Component):
    source = (
        "PMID 17081983 EGF stimulation is upstream. PMC316780 mTOR "
        "phosphorylates Thr37/46 on eIF4E-associated 4E-BP1. Model "
        "phosphate count without resolving order. Borrow shared binding "
        "2/(U T), escape 0.5/T and 1/(U^2 T) transfers. Assume retained "
        "single-mark intermediate and closed protein pulse."
    )
    inhibitor: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    _rate = bp.route.activity * mtor * atp
    occupy = cycle(rate=bp.route.association * cap * inhibitor,
                   per_cycle=[move(1, inhibitor, bound), spend(1, cap)])
    escape = cycle(rate=bp.route.off * bound, per_cycle=[move(1, bound, inhibitor), form(1, cap)])
    first = cycle(rate=_rate * bound, per_cycle=[move(1, bound, single), move(1, atp, adp)])
    second = cycle(rate=_rate * single, per_cycle=[move(1, single, primed), move(1, atp, adp)],
                   publish_extent=True)


free = cell.stock(cytosol, "unprimed_eif4ebp1", U)
bound = cell.stock(cytosol, "map1b_eif4e_unprimed_4ebp1", U)
single = cell.stock(cytosol, "map1b_eif4e_one_p_4ebp1", U)
parts: tuple[Component, ...] = (
    EarlyCapPriming(inhibitor=free, cap=bp.cap, bound=bound, single=single,
                    primed=bp.bound, mtor=bp.mtor, atp=bp.atp_c, adp=bp.adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, single: 0 * U}
