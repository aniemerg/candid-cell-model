"""R-HSA-9825406, R-HSA-9732107 and PMID 24360906. Transfer a
Pax3 and Zic1 neural border input from Xenopus to conditional human
SNAI2 expression. Use the same two-input approximation as FOXD3,
without identifying individual binding sites or cell fate outcomes.

At fixed free PAX3 input vary ZIC1 and compare AJUBA use and FOXD3
output. PAX3 captured by FOXD3 is no longer an available signal.
Each translated SNAI2 chain leaves one ribosome free and can enter
the same nuclear pool used at CDH1. Keep promoter equivalents fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l05_foxd3 import pax3
from runs.contributions.l05_foxd3_expression import CrestExpression
from runs.contributions.l05_snai2 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


zic1, site, transcript = (cell.stock(nucleus, name, U) for name in (
    "available_zic1", "snai2_promoter", "snai2_rna",
))
message, inactive, engaged, chain = (cell.stock(cytosol, name, U) for name in (
    "snai2_mrna", "snai2_short_tail", "snai2_ribosomes", "new_snai2",
))
parts: tuple[Component, ...] = (
    CrestExpression(first=pax3, second=zic1, site=site, productive=ac.productive, opened=ac.opened,
                    closed=ac.closed, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    transcript=transcript, message=message, chain=chain, factor=factor).named("snai2_expression"),
    tr.MessageDecay(message=message, inactive=inactive).named("snai2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_snai2"),
    synthesis(zic1, 0 * U / T, source="Optional nuclear ZIC1 supply."),
    degradation(zic1, 0.1 / T, source="Borrow PAX3 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (zic1, site, transcript, message, inactive, engaged, chain)}
