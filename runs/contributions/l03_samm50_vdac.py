"""Q9Y512 PMID 17510655 human mitochondrial VDAC assembly.
Transfer the dependence on SAMM50 and metaxins to the VDAC2
cohort of PMID 40080546. Resolve only the dimers available to
stalled TOM arrays. Do not infer conductance or constitutive
dimerization of the entire membrane population.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_pink1_tom import vdac_pair
from runs.contributions.l03_samm50 import active
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VdacInsertion(Component):
    source = (
        "Borrow TOMM40 capture and insertion slopes. Buffer IMS "
        "chaperones and assume a stable pair forms at 1 U/T with "
        "two U inserted. Neglect loss during this import pulse."
    )
    sam: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    association = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * sam * client,
                 per_cycle=[move(1, client, bound), spend(1, sam)])
    fold = cycle(rate=insertion * bound,
                 per_cycle=[move(1, bound, inserted), form(1, sam)])
    pair = cycle(rate=association * inserted * inserted,
                 per_cycle=[spend(2, inserted), form(1, paired)], publish_extent=True)


message, engaged, cargo, outer, ims, held, inserted = (
    cell.stock(cytosol, "vdac2_" + name, U) for name in (
        "mrna", "ribosomes", "precursor", "tom_bound", "ims", "sam_bound", "inserted",
    )
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_vdac2"),
    TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=ims).named("vdac2_passage"),
    VdacInsertion(sam=active, client=ims, bound=held, inserted=inserted, paired=vdac_pair),
)
# Replace 0.5 U standing dimers with 1 U cargo. Compare TOMM40
# insertion as SAMM50 varies. Each held unit sequesters one site
# and each free or array-bound dimer accounts for two chains.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, cargo, outer, ims, held, inserted)}
