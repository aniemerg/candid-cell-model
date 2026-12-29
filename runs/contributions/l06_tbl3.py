"""An upstream supply of l06_mpp10.partial. Reassign sets lacking
UTP-B to that input only after all six partners have been allocated.
Vary TBL3 message and follow free ribosomes, U3 engagement with 47S
and MPP10-dependent entry into MTR4 processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_mpp10 import partial
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class UtpB(Component):
    source = (
        "PMC4288182 human HEK293 PWP2 enrichment and PMID 34516797 "
        "human processome. Model one TBL3 and UTP12 per PWP2, WDR36, "
        "UTP18 and UTP6 set. Pairing first is an accounting assumption. "
        "Assume 1 T import and 1/(U T) assembly like MPP10. Count UTP-B "
        "in the recycled set. Hepatocyte TBL3 total half-life in hours "
        "does not resolve free subunit loss in T."
    )
    incoming: Stock = reads_amount(U)
    tbl3: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=incoming, target=tbl3, rate=transit * incoming)
    dock = cycle(rate=binding * tbl3 * partner, per_cycle=[move(1, tbl3, pair), spend(1, partner)])
    complete = cycle(rate=binding * pair * complement,
                     per_cycle=[move(1, pair, assembled), spend(1, complement)])
    reserve = cycle(rate=binding * assembled * other,
                    per_cycle=[move(1, other, ready), spend(1, assembled)], publish_extent=True)


message, engaged, incoming = (
    cell.stock(cytosol, name, U) for name in ("tbl3_mrna", "tbl3_ribosomes", "new_tbl3")
)
tbl3, partner, pair, complement, assembled, other = (
    cell.stock(nucleus, name, U) for name in (
        "free_tbl3", "free_utp12", "tbl3_utp12", "pwp2_wdr36_utp18_utp6", "available_utp_b",
        "u3_sets_before_utpb_mpp10",
    )
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=incoming).named("translate_tbl3"),
    Access(pool=tbl3).named("tbl3_access"),
    degradation(tbl3, 0.1 / T, source="Borrow MPP10 unassembled lifetime."),
    UtpB(incoming=incoming, tbl3=tbl3, partner=partner, pair=pair, complement=complement,
         assembled=assembled, other=other, ready=partial),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, incoming, tbl3, partner, pair, complement, assembled, other)
}
