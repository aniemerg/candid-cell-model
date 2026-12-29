"""Reactome R-HSA-9768643, CDH1 reporter evidence in Hep-2 cells
(PMID 25875782). Only enable targeting with a specified mature guide
cohort, excluded from generic other guides. Borrow AGO2 loading and
unbound guide turnover from l05_ago2. Assume one accessible footprint,
1 T maturation/export, 1 T encounter at 1 U target, 1/T dissociation
and 0.25/T loss of bound message competence. Count retired messages and
return intact loaded AGO2. Free AGO2 is shared with the CDC6 route."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.contributions.l04_zeb2 import rna
from runs.contributions.l05_ago2 import ago2


class CadherinTarget(Component):
    source = __doc__
    guide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ago2: Stock = reads_amount(U)
    export_rate = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    retirement = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    availability = share(loaded, capacity=ceiling * loaded, grant=proportional)
    resolution = share(bound, capacity=ceiling * bound, grant=proportional)
    export = flow(source=precursor, target=message, rate=export_rate * precursor)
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


guide = cell.stock(cytosol, "mir10b", U)
loaded = cell.stock(cytosol, "ago2_mir10b", U)
message = cell.stock(cytosol, "cdh1_mrna", U)
bound = cell.stock(cytosol, "cdh1_mir10b_ago2", U)
inactive = cell.stock(cytosol, "cdh1_inactive", U)
reaction = CadherinTarget(
    guide=guide,
    loaded=loaded,
    message=message,
    bound=bound,
    inactive=inactive,
    precursor=rna,
    ago2=ago2,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    guide: 0 * U,
    loaded: 0 * U,
    message: 0 * U,
    bound: 0 * U,
    inactive: 0 * U,
}
