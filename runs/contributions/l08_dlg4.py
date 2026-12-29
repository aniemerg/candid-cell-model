"""Follow the optional l08_apba1 NR2B pulse after distal delivery.

P78352 row 348676 (IPI Q13224). PMID 14529712 internalization assays
support PSD-95 opposing AP-2-dependent NR2B endocytosis. Use the limiting
case of protected bound receptors. Treat one distal vesicle equivalent as
one receptor cargo equivalent with other subunits and insertion machinery
available. No inference about ion conduction. Assume only freely mobile
DLG4 can reach these sites. This is a spatial competition hypothesis,
not evidence that PDZ and GK interactions are mutually exclusive.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l08_apba1 import distal
from runs.contributions.l11_recycling import EndocyticRecycling
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PostsynapticRetention(Component):
    source = (
        "Borrow LIN7 site rates and the Kir2.3 endocytosis time as matched "
        "illustrative benchmarks. Assume one T for arrival at the membrane, "
        "a single DLG4 per retained unit and a common pool with l12_scribble."
    )
    delivered: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    uptake = parameter(0.4 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    insert = flow(source=delivered, target=exposed, rate=arrival * delivered)
    anchor = cycle(
        rate=association * scaffold * exposed,
        per_cycle=[spend(1, scaffold), spend(1, exposed), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, scaffold), form(1, exposed)],
    )
    enter = flow(source=exposed, target=internal, rate=uptake * exposed, publish_total=True)


surface = cell.stock(cytosol, "unbound_surface_nr2b", U)
retained = cell.stock(cytosol, "dlg4_retained_nr2b", U)
internal = cell.stock(cytosol, "endosomal_nr2b", U)
retention = PostsynapticRetention(delivered=distal, scaffold=dlg4, exposed=surface,
                                  bound=retained, internal=internal).named("dlg4_postsynapticretention")
recycling = EndocyticRecycling(inside=internal, exposed=surface).named("nr2b_recycling")
parts: tuple[Component, ...] = (retention, recycling)
# Count retained once in each DLG4 and NR2B balance. Surface abundance
# is the sum of retained and unbound surface cargo.
start: dict[Stock, Quantity] = {surface: 0 * U, retained: 0 * U, internal: 0 * U}
