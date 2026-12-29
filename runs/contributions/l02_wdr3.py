"""CPX-2688, UniProt Q9UNX4, PMID 34516797. WDR3 supplies UTP12
to the existing nucleolar TBL3 pair. Replace a free UTP12 pulse
with a message. At fixed TBL3 message the same ribosomes supply both
partners. Follow UTP-B commitment to the MPP10 route and count WDR3
once in each pair, UTP-B and downstream or recycled set.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l06_tbl3 import partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class WdrThreeDelivery(Component):
    source = "Lump import and nucleolar localization at the TBL3 rate of 1/T."
    incoming: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=incoming, target=nuclear, rate=transit * incoming, publish_total=True)


message, engaged, incoming = states = tuple(cell.stock(cytosol, name, U) for name in (
    "wdr3_mrna", "wdr3_ribosomes", "new_wdr3",
))
# PMID 29449567 row 5382 primary hepatocyte WDR3 38.111 and
# 41.732 h include assembled forms. Avoid assigning total half-life
# to unpaired material. Assume equal free loss with TBL3.
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=incoming).named("translate_wdr3"),
    WdrThreeDelivery(incoming=incoming, nuclear=partner),
    Access(pool=partner).named("free_utp12_access"),
    degradation(partner, 0.1 / T, source="Borrow free TBL3 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
