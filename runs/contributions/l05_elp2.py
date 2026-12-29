"""Q6IA86. PMC11105301 summarizes two copies of each subunit.
Assume successive loading of ELP2 on two ELP1/ELP3 lobes before
recruitment of one hexameric ELP456 ring. Both sites equivalent.
One assembled unit enters l04_elp3, whose effective rate absorbs
site accessibility and whose ongoing supply and loss stay unchanged.
Allocate the optional assembly pulse from initial mature complexes.
At 0.25 U scaffold plus 0.5 U ELP2 and 0.25 U ring, initial binding
hazard 2/T and terminal ring capture 1/T are illustrative.
Follow cm5U production into ALKBH8 and URM1-dependent thiolation."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import share, proportional
from runs.contributions.l04_elp3 import active


class ElongatorAssembly(Component):
    source = __doc__
    elp2: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    docking = parameter(4 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(elp2, capacity=ceiling * elp2, grant=proportional)
    first = cycle(rate=2 * binding * scaffold * elp2,
                  per_cycle=[spend(1, scaffold), spend(1, elp2), form(1, single)])
    second = cycle(rate=binding * single * elp2,
                   per_cycle=[spend(1, single), spend(1, elp2), form(1, core)])
    finish = cycle(rate=docking * core * ring,
                   per_cycle=[spend(1, core), spend(1, ring), form(1, active)], publish_extent=True)


elp2 = cell.stock(cytosol, "free_elp2", U)
scaffold = cell.stock(cytosol, "paired_elp1_elp3", U)
single = cell.stock(cytosol, "single_elp2_elongator", U)
core = cell.stock(cytosol, "elp123_core", U)
ring = cell.stock(cytosol, "elp456_ring", U)
reaction = ElongatorAssembly(
    elp2=elp2,
    scaffold=scaffold,
    single=single,
    core=core,
    ring=ring,
    active=active,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    elp2: 0 * U,
    scaffold: 0 * U,
    single: 0 * U,
    core: 0 * U,
    ring: 0 * U,
}
