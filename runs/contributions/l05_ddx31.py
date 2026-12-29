"""Q9H8H2 PMID 23019224, endogenous nucleolar association and
pre-rRNA measurements in human renal carcinoma cells. Test only
the physical retention hypothesis in a normal nucleolar cohort.
No inference of direct catalysis on RNA or a transcription rate.
Treat the retained functional NPM1 unit as unavailable to shuttle
during residence. Assume exclusion from RPS9 capture as a limiting
case. Compare pre-60S export through NMD3 and free RPS9 at fixed
NPM1. Count each complex once in both balances. Borrow RPS9
chaperone encounter and 1 T residence, free loss only."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l05_nmd3 import npm1


class NucleolarResidence(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    npm1: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(active, capacity=ceiling * active, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    retain = cycle(rate=association * active * npm1,
                   per_cycle=[move(1, active, bound), spend(1, npm1)], publish_extent=True)
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, active), form(1, npm1)])


active = cell.stock(nucleus, "nucleolar_ddx31", U)
bound = cell.stock(nucleus, "ddx31_npm1", U)
reaction = NucleolarResidence(
    active=active,
    bound=bound,
    npm1=npm1,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    bound: 0 * U,
}
