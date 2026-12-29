"""PRRT1 occupancy during the return of internalized AMPA channels.

Q99946 643992 (ISS). PMID 34408636 reports interactions with GluA1-4
and endosomal localization. PMC11703197 supports a recycling defect for
GluA1-containing receptors in hippocampal neurons. Applying that direction
to GluA4 homomers is hypothetical. Leave conductance and uptake unchanged
per surface receptor. Reuse the original surface sodium influx.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l12_gria4 import surface, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AmpaReturn(Component):
    source = (
        "Count one PRRT1 occupancy unit per loaded tetramer. Assume "
        "productive sorting releases PRRT1 upon surface return, with "
        "a 1 T loaded trip versus 5 T unassisted. Choose 0.4/T uptake "
        "on the scale of generic receptor recycling. Close both cohorts "
        "during the pulse without endosomal degradation."
    )
    exposed: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(internal, capacity=ceiling * internal, grant=proportional)
    retrieval = parameter(0.4 / T, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    enter = flow(source=exposed, target=internal, rate=retrieval * exposed)
    slow = flow(source=internal, target=exposed, rate=basal * internal)
    bind = cycle(rate=capture * internal * free,
                 per_cycle=[spend(1, internal), spend(1, free), form(1, occupied)])
    fast = cycle(rate=recovery * occupied,
                 per_cycle=[spend(1, occupied), form(1, exposed), form(1, free)], publish_extent=True)


internal = receptor("endosomal")
occupied = receptor("prrt1_bound")
free = cell.stock(cytosol, "available_prrt1", U)
recycling = AmpaReturn(exposed=surface, internal=internal, free=free, occupied=occupied)
parts: tuple[Component, ...] = (recycling,)
# Add four GluA4 subunit equivalents to activate the route. Both internal
# and occupied count four chains, and free + occupied counts PRRT1.
start: dict[Stock, Quantity] = {internal: 0 * U, occupied: 0 * U, free: 1 * U}
