"""Compare CFAP65 recruitment and SPAG16 decoration across
MYCBPAP transcript pulses at fixed CFAP70. Count each completed
anchor equivalent in cytosol, cilium, projection, decorated forms
and losses. Keep the acrosomal isoform outside this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cfap70 import anchor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class C2aDelivery(Component):
    source = (
        "Q8TBZ2 PMC11385322 mouse central apparatus MYCBPAP and "
        "association with CFAP65/70. Extrapolate to human motile "
        "cilia R-HSA-9998414. One chain represents one accessible "
        "anchor equivalent, accessory factors buffered. Pool targeting "
        "and ciliary entry into an assumed 1 T delay as for tubulin. "
        "No assignment of a specific IFT carrier or clathrin role."
    )
    soluble: Stock = reads_amount(U)
    ciliary: Stock = reads_amount(U)
    targeting = parameter(1 / T, nonnegative=True)
    enter = flow(source=soluble, target=ciliary, rate=targeting * soluble, publish_total=True)


message, inactive, busy, chain = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mycbpap_mrna", "inactive_mycbpap_mrna", "mycbpap_ribosomes", "cytosolic_mycbpap",
))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("mycbpap_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_mycbpap"),
    C2aDelivery(soluble=chain, ciliary=anchor),
    Access(pool=chain).named("mycbpap_entry_access"),
    degradation(chain, 0.1 / T, source="Assume free lifetime ten times targeting delay."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
