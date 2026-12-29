"""SorCS1-dependent sorting of a finite NRXN2 pulse.

Q8WY21 GO:0006892. PMC4692362 Figs 4-5 found Nrxn2 in SorCS1
complexes and less surface Nrxn2 after SorCS1 loss in cortical neurons.
Transfer this direction to human NRXN2-beta conditionally. One occupied
sorting unit represents association, without assuming direct binding,
isoform selectivity or a signaling cascade.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_nrxn2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurexinSorting(Component):
    source = (
        "Assume contacts protect NRXN2 from uptake. Unbound receptors "
        "internalize at the NLG1 dissociation scale. Borrow a 1 T sorted "
        "trip from the AMPA recycling scenario. Unsorted cargo remains "
        "endosomal during this short pulse. Compare NLG1 contacts after "
        "equal NRXN2 delivery with or without free SorCS1."
    )
    exposed: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    uptake = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    retrieve = flow(source=exposed, target=endosomal, rate=uptake * exposed)
    sort = cycle(rate=capture * endosomal * free,
                 per_cycle=[spend(1, endosomal), spend(1, free), form(1, loaded)])
    recycle = cycle(rate=delivery * loaded, publish_extent=True,
                    per_cycle=[spend(1, loaded), form(1, free), form(1, exposed)])


endosomal = cell.stock(cytosol, "endosomal_nrxn2_beta", U)
free = cell.stock(cytosol, "available_sorcs1", U)
loaded = cell.stock(cytosol, "sorcs1_nrxn2_beta", U)
sorting = NeurexinSorting(exposed=surface, endosomal=endosomal, free=free, loaded=loaded)
parts: tuple[Component, ...] = (sorting,)
# Add endosomal and loaded to the l02_nrxn2 delivered receptor balance.
# Free plus loaded is a closed sorting capacity matching apposed sites.
start: dict[Stock, Quantity] = {endosomal: 0 * U, free: 0.5 * U, loaded: 0 * U}
