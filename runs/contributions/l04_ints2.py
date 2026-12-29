"""Q9H0H0. Human Integrator structures summarized in PMC10866050
Fig 3B put INTS2 in the INTS1:2:7 backbone. Resolve assembly of
one each before INTS12 engagement. Treat the encounter as concerted
without inferring stoichiometry of isolated dimers. Assume exchange
only while the backbone is incomplete. Compare 0.1 and 1 U INTS2
with matched INTS12, INTS5:8 and U2 precursor for PHAX delivery and
PP2A recruitment. Include every subsequent scaffold in all three totals.
Hepatocyte half-lives in hours do not calibrate this closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_ints12 import incomplete
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BackboneFormation(Component):
    source = "Borrow 1 T assembly at unit partners and 10 T residence from INTS12."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    seventh: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=binding * first * second * seventh,
                 per_cycle=[spend(1, first), spend(1, second), spend(1, seventh), form(1, trimer)],
                 publish_extent=True)
    split = cycle(rate=release * trimer,
                  per_cycle=[spend(1, trimer), form(1, first), form(1, second), form(1, seventh)])


ints1, ints2, ints7 = (
    cell.stock(nucleus, name, U) for name in ("free_ints1", "free_ints2", "free_ints7")
)
parts: tuple[Component, ...] = (
    Access(pool=incomplete).named("ints2_trimer_access"),
    BackboneFormation(first=ints1, second=ints2, seventh=ints7, trimer=incomplete),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ints1, ints2, ints7)}
