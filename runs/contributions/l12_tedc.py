"""CPX-26550, PMID 40067174. Human cell evidence supports an
independent TEDC1:TEDC2 pair, a four-protein complex and central
scaffold recruitment to triplet-bearing walls. Distinguish wall
competence from length. Assume assembly acts as a retained local
factor permitting POC5 recruitment, without direct POC5 binding.

Replace an equivalent l08_ccdc15.vacant pulse with immature sites.
At fixed POC5 vary TUBE1 and follow POC1B incorporation and CPLANE
positioning. Count one of each factor per complex. Count one POC5
in each newly competent site including subsequent occupied, built
or closed states. Ignore later disassembly during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_ccdc15 import vacant
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TedPair(BAF45Binding):
    source = "Assume 1:1 pairing, 1/(U T) association and 2 T residence before commitment."


class WallCompetence(Component):
    source = (
        "Assume effective simultaneous capture of delta and epsilon "
        "at 1 T for unit inputs, followed by 1 T site maturation at "
        "unit POC5 and complex. Other wall material permissive."
    )
    pair: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    epsilon: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    wall: Stock = reads_amount(U)
    poc: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    complete = cycle(rate=assembly * pair * delta * epsilon,
                     per_cycle=[move(1, pair, complex_), spend(1, delta), spend(1, epsilon)])
    mature = cycle(rate=recruitment * complex_ * wall * poc,
                   per_cycle=[move(1, wall, competent), spend(1, poc)], publish_extent=True)


first, second, pair, delta, epsilon, complex_, wall, poc = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_tedc1", "free_tedc2", "tedc1_tedc2", "free_tubd1", "free_tube1",
        "centriole_ted_tubulin", "immature_centriole_wall", "available_poc5",
    )
)
parts: tuple[Component, ...] = (
    TedPair(scaffold=first, partner=second, assembled=pair),
    Access(pool=pair).named("ted_pair_access"),
    WallCompetence(pair=pair, delta=delta, epsilon=epsilon, complex_=complex_, wall=wall,
                   poc=poc, competent=vacant),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
