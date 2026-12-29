"""P78334 RHEA:29823. PMID 9882711, alpha1-beta3-epsilon in
L929 cells, reports spontaneous and GABA-gated chloride conductance.
Assume the epsilon chain replaces gamma2 in a 2:2:1 pentamer.
Compare KCC2 recovery at equal paired subunit supply with and without
epsilon in the absence of agonist, then add a finite GABA input.

Each pentamer retains two alpha1-beta3 pairs and one epsilon. Only
the agonist-bound state carries two GABA. Spontaneous openings do
not contribute to the ligand count. Protein renewal and removal are
omitted over the delivery pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpsilonChannel(Component):
    source = (
        "Borrow gamma2 assembly, gating and symmetric Cl scales at "
        "zero voltage in equal volumes. Assume 5% effective unliganded "
        "activity. Absolute patch currents cannot calibrate that fraction. "
        "Allow two pair-pool equivalents per T for both assembly routes."
    )
    pair: Stock = reads_amount(U)
    epsilon: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    unbound: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    spontaneous = parameter(0.05, within=(0, 1))
    permeability = parameter(1 / (U * T), nonnegative=True)
    _rate = permeability * (bound + spontaneous * unbound)
    complete = cycle(rate=assembly * pair * pair * epsilon,
                     per_cycle=[spend(2, pair), spend(1, epsilon), form(1, assembled)], publish_extent=True)
    open_bound = cycle(rate=activation * unbound * agonist * agonist,
                       per_cycle=[move(1, unbound, bound), spend(2, agonist)])
    reset = cycle(rate=release * bound, per_cycle=[move(1, bound, unbound), form(2, agonist)])
    enter = flow(source=co, target=ci, rate=_rate * co, publish_total=True)
    leave = flow(source=ci, target=co, rate=_rate * ci, publish_total=True)


epsilon = cell.stock(cytosol, "er_gabre", U)
er, loaded, outbound, golgi, unbound, bound = (
    cell.stock(cytosol, "gaba_13e_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "unbound", "bound")
)
route = EpsilonChannel(pair=g.pair, epsilon=epsilon, assembled=er, unbound=unbound, bound=bound,
                       agonist=g.outside, ci=g.chloride_in, co=g.chloride_out)
parts: tuple[Component, ...] = (
    route, Access(pool=g.pair).named("gaba13_pair_access"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gabre_budding"),
    coat.SurfaceDelivery(arrived=golgi, exposed=unbound).named("gabre_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (epsilon, er, loaded, outbound, golgi, unbound, bound)
}
