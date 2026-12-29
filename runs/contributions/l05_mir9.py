"""Reactome R-HSA-9768616 and human mammary cell CDH1 targeting
(PMID 20173740). Use an optional mature miR-9 cohort outside the
generic guide stock. Resolve the first occupied message only, ignoring
co-occupancy even for distinct sites. Assume equal kinetics to miR-10b
and a 3/T combined message access limit as for AGO2. Return loaded
complex on release or message retirement. Unloading loses one guide."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.contributions.l05_mir10b import message, inactive
from runs.contributions.l05_ago2 import ago2


class Mir9Competition(Component):
    source = __doc__
    guide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ago2: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    retirement = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(message, capacity=ceiling * message, grant=proportional)
    availability = share(loaded, capacity=ceiling * loaded, grant=proportional)
    resolution = share(bound, capacity=ceiling * bound, grant=proportional)
    load = cycle(rate=association * guide * ago2,
                 per_cycle=[spend(1, guide), spend(1, ago2), form(1, loaded)])
    unload = flow(source=loaded, target=ago2, rate=retirement * loaded, publish_total=True)
    bind = cycle(rate=association * message * loaded,
                 per_cycle=[spend(1, message), spend(1, loaded), form(1, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, loaded), form(1, message)])
    silence = cycle(rate=retirement * bound,
                    per_cycle=[spend(1, bound), form(1, loaded), form(1, inactive)],
                    publish_extent=True)


guide = cell.stock(cytosol, "mir9", U)
loaded = cell.stock(cytosol, "ago2_mir9", U)
bound = cell.stock(cytosol, "cdh1_mir9_ago2", U)
reaction = Mir9Competition(
    guide=guide,
    loaded=loaded,
    bound=bound,
    message=message,
    inactive=inactive,
    ago2=ago2,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    guide: 0 * U,
    loaded: 0 * U,
    bound: 0 * U,
}
