"""Q9H9G7. Human AGO small-RNA profiling PMC3127082 motivates
shared access to mature miRNAs. Assume equal access for miR-200c
and reversible CDH11 blockade as a conditional paralog comparison
(PMID 23497265 for guide and target only). No AGO3-specific affinity
or slicing inferred from PMID 29040713, where cutting was guide
dependent. Borrow l06_cdh11 encounters and off rates. Retire guide
after 4 T mean unloaded-target lifetime. Count one guide and one
AGO3 in each RISC, plus one template only while engaged. Compare
CDH11 starts and availability of AGO2 for the CDH11 variant."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l06_cdh11 import guide, message


class ParalogLoading(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    partition = share(guide, capacity=ceiling * guide, grant=proportional)
    choices = share(loaded, capacity=ceiling * loaded, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    retirement = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=binding * active * guide,
                 per_cycle=[spend(1, active), spend(1, guide), form(1, loaded)])
    retire = cycle(rate=retirement * loaded,
                   per_cycle=[spend(1, loaded), form(1, active), form(1, retired)])
    bind = cycle(rate=binding * loaded * message,
                 per_cycle=[spend(1, loaded), spend(1, message), form(1, occupied)],
                 publish_extent=True)
    detach = cycle(rate=escape * occupied,
                   per_cycle=[spend(1, occupied), form(1, loaded), form(1, message)])


active = cell.stock(cytosol, "free_ago3", U)
loaded = cell.stock(cytosol, "ago3_mir200c", U)
occupied = cell.stock(cytosol, "ago3_mir200c_cdh11", U)
retired = cell.stock(cytosol, "retired_ago3_mir200c", U)
reaction = ParalogLoading(
    active=active,
    loaded=loaded,
    occupied=occupied,
    retired=retired,
    guide=guide,
    message=message,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    loaded: 0 * U,
    occupied: 0 * U,
    retired: 0 * U,
}
