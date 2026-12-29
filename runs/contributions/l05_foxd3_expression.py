"""R-HSA-9732107 and PMID 23615280, 24360906. Transfer neural
crest FOXD3 dependence on SNAI2 and SOX9 to an optional human
promoter. Read the factors as regulatory inputs without assuming
direct DNA contacts. At matched SNAI2 compare PAX3 occupancy and
MITF-M output across SOX9 supplies. Count FOXD3 engaged ribosomes
in the shared inventory and each new chain through nuclear import.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l05_foxd3 import foxd3
from runs.contributions.l05_snai2 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CrestExpression(Component):
    source = (
        "Assume independent half responses at 0.5 U and a small "
        "0.001 U footprint in background Pol II. Borrow MITF-M 1 T "
        "mRNA export including processing and 1 T chain import."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    _fraction = first / (0.5 * U + first) * second / (0.5 * U + second)
    write = flow(source=external("implicit_nucleotides"), target=transcript,
                 rate=ac.elongation.turnover * productive * ac.recruitable.of(site, opened, closed)
                 * _fraction / (actb + aldh2 + 1 * U), publish_total=True)
    export = flow(source=transcript, target=message, rate=transit * transcript)
    enter = flow(source=chain, target=factor, rate=transit * chain)


sox9, site, transcript = (cell.stock(nucleus, name, U) for name in (
    "available_sox9", "foxd3_promoter", "foxd3_rna",
))
message, inactive, engaged, chain = (cell.stock(cytosol, name, U) for name in (
    "foxd3_mrna", "foxd3_short_tail", "foxd3_ribosomes", "new_foxd3",
))
parts: tuple[Component, ...] = (
    CrestExpression(first=factor, second=sox9, site=site, productive=ac.productive, opened=ac.opened,
                    closed=ac.closed, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    transcript=transcript, message=message, chain=chain, factor=foxd3),
    tr.MessageDecay(message=message, inactive=inactive).named("foxd3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_foxd3"),
    synthesis(sox9, 0 * U / T, source="Optional nuclear SOX9 supply."),
    degradation(sox9, 0.1 / T, source="Assume same lifetime as SOX10."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sox9, site, transcript, message, inactive, engaged, chain)}
