"""One branch of the existing major first-step cohort needs SRRM1.

Q8IYB3 GO:0071006. Nuclear extract depletion experiments (PMID 9531537)
support substrate-dependent first-step coactivation by SRm160/300.
Represent a requirement established during earlier assembly as a
delay before DHX16 priming. This accounting boundary does not specify
when SRRM1 first binds. Assume half of marker exits enter this branch
(l04_priming.dependent). Neither reporter gene is assigned a particular
requirement. Total input remains the original CWC22 return flux.

Hold a closed cohort of competent coactivator sets, with SRm300 and SR
partners implicit. Assume a 0.5 T encounter delay at unit availability
and 0.5 T residence, together matching the 1 T priming scale. Return
to the existing waiting pool so the single branching flux still drives
DHX38 without additional RNA or duplicated ATP demand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_priming as prior
from runs.nuclear_inventory import cell, nucleus


class Coactivation(Component):
    source = "Q8IYB3. One finite SRRM1-containing set per dependent commitment."
    free: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    bind = cycle(
        rate=capture * free * pending,
        per_cycle=[spend(1, free), spend(1, pending), form(1, bound)],
    )
    deliver = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, ready)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "available_srrm1_sets", U)
bound = cell.stock(nucleus, "srrm1_committed", U)
gate = Coactivation(free=free, pending=prior.pending, bound=bound, ready=prior.waiting)
parts: tuple[Component, ...] = (gate,)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}
