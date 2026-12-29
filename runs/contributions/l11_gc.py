"""An optional hepatic GC pulse uses COPII before extracellular loading.

Use ER, Golgi and extracellular state labels following l11_copii. All
six carrier states conserve protein. Free + bound conserves calcidiol.
Its free fraction is undefined if neither ligand state is supplied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalcidiolBinding(Component):
    source = (
        "P02774 row 114962 IDA, PMID 11799400. PMC6965021 summarizes "
        "human vitamin D binding protein Ka near 1.5e8/M at 37 C, hence "
        "Kd ~6.7 nM. Assume one site and a fixed extracellular volume "
        "where 1 U corresponds to 10 nM for both partners. Choose "
        "1/T dissociation and 1.5/(U T) association to preserve that "
        "ratio. Absolute timescale illustrative. Omit albumin and clearance."
    )
    carrier: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1.5 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * carrier * ligand,
        per_cycle=[spend(1, carrier), spend(1, ligand), form(1, bound)],
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, carrier), form(1, ligand)],
    )


er = cell.stock(cytosol, "er_gc", U)
loaded = cell.stock(cytosol, "copii_gc", U)
outbound = cell.stock(cytosol, "outbound_gc", U)
golgi = cell.stock(cytosol, "golgi_gc", U)
free = cell.stock(cytosol, "secreted_free_gc", U)
ligand = cell.stock(cytosol, "extracellular_free_calcidiol", U)
bound = cell.stock(cytosol, "secreted_gc_calcidiol", U)
export = coat.Budding(
    cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("gc_export")
# Borrow the surface-delivery transit delay for secretion of soluble GC.
secretion = coat.SurfaceDelivery(arrived=golgi, exposed=free).named("gc_secretion")
binding = CalcidiolBinding(carrier=free, ligand=ligand, bound=bound)
parts: tuple[Component, ...] = (export, secretion, binding)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, free, ligand, bound)}
