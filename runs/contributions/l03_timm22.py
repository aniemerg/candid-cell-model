"""Q9Y584. Human Tim29 assembly and stability PMC5016092,
human TIM22 structure PMC8027037. Use one inserted TIMM22,
one TIMM29 and one AGK plus associated small TIM complement
per new groove. Keep resident partners separate from itinerant
client slots. Assume membrane insertion after TOM passage is
rapid at permissive potential. Matrix indexes the inner membrane.
l03_agk forms the complement from one AGK and the l03_timm10b hexamer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l03_timm9 import timm22
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Tim22Assembly(Component):
    source = (
        "Lump recruitment of both partners without fixing an "
        "assembly order. Borrow one T for unit inputs from carrier "
        "handoff. No direct catalytic role for AGK lipid kinase."
    )
    insertase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * insertase * scaffold * partners,
                 per_cycle=[move(1, insertase, channel), spend(1, scaffold), spend(1, partners)],
                 publish_extent=True)


message, engaged, precursor, transit = (
    cell.stock(cytosol, "timm22_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_timm22", U)
scaffold = cell.stock(matrix, "available_timm29", U)
partners = cell.stock(matrix, "agk_small_tim_complement", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_timm22"),
    TomTransit(pore=free, cargo=precursor, engaged=transit, delivered=inserted).named("timm22_passage"),
    Tim22Assembly(insertase=inserted, scaffold=scaffold, partners=partners, channel=timm22),
    degradation(timm22, 0.05 / T, source="Borrow 20 T free lifetime from other inner membrane machinery."),
)
# At equal SLC25A20 input vary available TIMM29. Each completion
# adds one groove counted in free plus all engaged states until loss.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (message, engaged, precursor, transit, inserted, scaffold, partners)
}
