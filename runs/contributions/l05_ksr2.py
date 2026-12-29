"""Q6VAB6 PMID 21441910 human KSR2 domain and rabbit MEK1,
BRAF-dependent relay. Borrow the trans-substrate interpretation
of KSR1 (doi:10.1038/nature25478). Do not infer full activation
from intrinsic KSR2 kinase activity in vitro. One MEK1 held per
scaffold, separate MEK1 activated by BRAF. Use existing KSR1
association, release and transfer scales. For equal recruitment
with K = 1 U, add only the increment from x/(K+x) to
(x+y)/(K+x+y), x and y the two loaded scaffolds. Compare ERK2
activation at fixed BRAF as MEK1 is diverted into bound states."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l11_ksr1 import bound as prior, braf, substrate, mek1, atp_c, adp_c, relay


class SecondRelay(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    prior: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    braf: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    bind = cycle(rate=relay.association * active * free,
                 per_cycle=[move(1, active, held), spend(1, free)])
    detach = cycle(rate=relay.release * held,
                   per_cycle=[move(1, held, active), form(1, free)])
    _extra = held / (1 * U + prior + held) * (1 * U) / (1 * U + prior)
    activate = cycle(rate=relay.activity * braf * _extra * free * atp,
                     per_cycle=[move(1, free, product), move(2, atp, adp)],
                     publish_extent=True)


active = cell.stock(cytosol, "available_ksr2", U)
held = cell.stock(cytosol, "ksr2_mek1", U)
reaction = SecondRelay(
    active=active,
    held=held,
    prior=prior,
    free=substrate,
    product=mek1,
    braf=braf,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    held: 0 * U,
}
