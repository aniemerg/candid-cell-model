"""Q9BZD2 GO:0015213. PMID 15701636 reports partial lysosomal
colocalization in human cells and acidic pH dependence in transport
assays. Apply only the lumen-to-cytosol limb during a short acidic
lumen pulse with rapid cytosolic trapping by UCK1. This approximation
fails near equilibration or if cytosolic uridine builds up.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_uck1 import uridine
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UridineRelease(Component):
    source = (
        "Treat acidity as permissive and transport as equilibrative "
        "with negligible return. In the dilute limit assume 0.1/T "
        "at unit ENT3, tenfold slower than UCK1 at unit ATP and kinase."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    efficiency = parameter(0.1 / (U * T), nonnegative=True)
    export = flow(source=lumen, target=cytosolic, rate=efficiency * carrier * lumen,
                  publish_total=True)


active = cell.stock(lysosome, "active_slc29a3", U)
lumen = cell.stock(lysosome, "free_uridine", U)
release = UridineRelease(carrier=active, lumen=lumen, cytosolic=uridine)
parts: tuple[Component, ...] = (
    release,
    synthesis(active, 0.05 * U / T, source="Assume balanced insertion at unit ENT3."),
    degradation(active, 0.05 / T, source="Borrow illustrative UCK1 mean lifetime 20 T."),
)
# At unit lumen input compare with carrier and delivery absent. Lumen
# plus cytosolic uridine plus UCK1 extent counts the isolated input.
# CMPK1 can consume its UMP, so use extent rather than net UMP change.
start: dict[Stock, Quantity] = {active: 1 * U, lumen: 0 * U}
