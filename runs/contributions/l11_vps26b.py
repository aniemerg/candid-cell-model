"""A distinct endosomal pulse competes at trans-Golgi fusion.

The AP-5 tracer stays separate at every step. Both cohorts consume the
same ready SNARE sets and return cis sets to the existing NSF component.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l08_ap5 as retrieval
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetromerSorting(Component):
    source = (
        "CPX-7843 Description, 1:1:1 VPS26B/VPS29/VPS35 by paralogy "
        "(ECO:0005546). PMID 21920005, tagged VPS26 paralogues in HEK293: "
        "no detected CI-M6PR interaction with the B complex. Exclude that "
        "cargo. Assume an eligible transmembrane cohort and competing "
        "retention in a separate endosomal sink over this pulse. One "
        "preassembled trimer capacity unit per sorted carrier until release. "
        "Borrow synthetic AP-5 capture and uncoating scales. At 0.25 U "
        "sorter, trapping and sorting have equal initial hazards."
    )
    eligible: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    retention = parameter(0.25 / T, nonnegative=True)
    capacity = parameter(2 / T, nonnegative=True)
    allocation = share(eligible, capacity=capacity * eligible, grant=proportional)
    trap = flow(source=eligible, target=retained, rate=retention * eligible)
    sort = cycle(
        rate=binding * sites * eligible,
        per_cycle=[spend(1, sites), spend(1, eligible), form(1, held)],
    )
    release = cycle(
        rate=exit_rate * held,
        per_cycle=[spend(1, held), form(1, released), form(1, sites)],
        publish_extent=True,
    )


class GolgiAccess(Component):
    source = (
        "Assume shared endosome-to-Golgi fusion capacity. Allocate in "
        "proportion to requests above one ready-set turnover per T, "
        "half the synthetic pairing hazard for 1 U mobile carriers."
    )
    ready: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    sharing = share(ready, capacity=ceiling * ready, grant=proportional)


eligible = cell.stock(cytosol, "vps26b_eligible_cargo", U)
free = cell.stock(cytosol, "vps26b_retromer", U)
held = cell.stock(cytosol, "vps26b_bound_cargo", U)
mobile = cell.stock(cytosol, "vps26b_retrieval_carriers", U)
retained = cell.stock(cytosol, "vps26b_retained_cargo", U)
arrived = cell.stock(cytosol, "vps26b_golgi_cargo", U)
sorting = RetromerSorting(
    eligible=eligible, sites=free, held=held, released=mobile, retained=retained,
)
access = GolgiAccess(ready=retrieval.ready)
arrival = retrieval.Arrival(
    mobile=mobile, ready=retrieval.ready, cis=retrieval.cis, arrived=arrived,
).named("vps26b_arrival")
parts: tuple[Component, ...] = (sorting, access, arrival)
# Pulse supplied explicitly. Cargo sums over five states, free + held tracks trimer.
start: dict[Stock, Quantity] = {
    eligible: 0 * U, free: 0.25 * U, held: 0 * U, mobile: 0 * U,
    retained: 0 * U, arrived: 0 * U,
}
