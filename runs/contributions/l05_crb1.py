"""P82279 GO:0045177 and GO:0045197. Human retinal localization and
association with PALS1 and MPP4 (PMID 15914641) motivate reversible
scaffold recruitment after surface arrival. Assume one accessible site
per CRB1 and buffered accessory proteins. Apply shared COPII transport
to a pulse of ER CRB1. Use the existing 0.5/T surface delivery scale,
then assume 1 T capture at unit free PALS1 and 2 T residence. Count
bound CRB1 in both inventories. No inference of polarity establishment."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions import l11_copii as coat


class ApicalCapture(Component):
    source = __doc__
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    pals1: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    expose = flow(source=golgi, target=surface, rate=delivery * golgi)
    attach = cycle(
        rate=binding * surface * pals1,
        per_cycle=[spend(1, surface), spend(1, pals1), form(1, bound)], publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, surface), form(1, pals1)],
    )


er = cell.stock(cytosol, "crb1_er", U)
loaded = cell.stock(cytosol, "crb1_copii", U)
outbound = cell.stock(cytosol, "crb1_outbound", U)
golgi = cell.stock(cytosol, "crb1_golgi", U)
surface = cell.stock(cytosol, "apical_crb1", U)
pals1 = cell.stock(cytosol, "available_pals1", U)
bound = cell.stock(cytosol, "apical_crb1_pals1", U)
reaction = ApicalCapture(
    golgi=golgi,
    surface=surface,
    pals1=pals1,
    bound=bound,
)
export = coat.Budding(
    cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("export_crb1")
parts: tuple[Component, ...] = (reaction, export)
start: dict[Stock, Quantity] = {
    er: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    surface: 0 * U,
    pals1: 1 * U,
    bound: 0 * U,
}
