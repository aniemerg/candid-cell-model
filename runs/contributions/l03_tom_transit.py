"""Reactome R-HSA-1268022. TOMM40 precursors use existing pores
before SAM insertion. TIMM23 precursors leave for small TIMs on
the IMS face. Count that face in the destination membrane module.
Treat TOM receptors as part of each accessible TOM core.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_tom import free, occupied
from runs.contributions.l03_samm50 import incoming
from runs.contributions.l03_timm23_import import precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TomTransit(Component):
    source = (
        "Borrow PINK1 capture 1/(U T) and transit 1/T. Assume "
        "one pore per precursor and prompt IMS presentation. Ignore "
        "turnover during transit compared with TOMM40 half-life "
        "175 h in hepatocytes (PMID 29449567 Data 2 row 4995)."
    )
    pore: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * pore * cargo,
                    per_cycle=[move(1, cargo, engaged), spend(1, pore)])
    transit = cycle(rate=passage * engaged,
                    per_cycle=[move(1, engaged, delivered), form(1, pore)], publish_extent=True)


tom, tim, barrel_bound, channel_bound = (
    cell.stock(cytosol, name, U) for name in (
        "new_tomm40", "new_timm23", "tom_engaged_tomm40", "tom_engaged_timm23",
    )
)
parts: tuple[Component, ...] = (
    TomTransit(pore=free, cargo=tom, engaged=barrel_bound, delivered=incoming).named("tom40_passage"),
    TomTransit(pore=free, cargo=tim, engaged=channel_bound, delivered=precursor).named("tim23_passage"),
    Access(pool=free).named("tom_entry_access"),
    Access(pool=occupied).named("pink1_transit_or_retention"),
)
# Count each engagement once in pore and cargo inventories. A TOMM40
# pulse diverts pores before SAM and partner capture can add new ones.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tom, tim, barrel_bound, channel_bound)}
