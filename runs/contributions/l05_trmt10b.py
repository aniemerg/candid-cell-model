"""Q6PF06. Human HAP1 mapping and enzyme assays (PMC7293042)
assign A9 of tRNA-Asp to TRMT10B. Use this human result over the
G9 family annotation in the queue. SAM gives one methyl group
and SAH. Treat TRMT10B as nuclear for this cohort.

Resolve access after the two NSUN2 marks. Order is assumed. Borrow
the 1/T transfer at 4 U SAM and unit enzyme and 1/T export from
NSUN2. Unmodified A9 can bypass this step via the existing export.
Merge after transport with no inference of a change to cleavage or
charging. The transfer extent counts A9 marks beyond export."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move, share, proportional
from runs.contributions.l05_asptrna import nuclear, exported
from runs.contributions.l07_kmt2a import sam, sah


class AspAdenosineMethylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    transfer = cycle(rate=activity * active * acceptor * sam,
                     per_cycle=[move(1, acceptor, marked), move(1, sam, sah)],
                     publish_extent=True)
    export = flow(source=marked, target=arrived, rate=transit * marked, publish_total=True)


active = cell.stock(nucleus, "active_trmt10b", U)
marked = cell.stock(nucleus, "asp_trna_m5c_2_m1a9", U)
reaction = AspAdenosineMethylation(
    active=active,
    marked=marked,
    acceptor=nuclear[2],
    arrived=exported[2],
    sam=sam,
    sah=sah,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    marked: 0 * U,
}
