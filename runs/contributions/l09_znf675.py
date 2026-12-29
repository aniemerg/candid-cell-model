"""Q8TD23. PMID 38958676 human HES1 promoter studies and
https://pure.uva.nl/ws/files/54140005/Chapter_5.pdf Fig 5.
Select the direct repression hypothesis for a short pulse before
new HES1 protein feedback. Altered autoregulation can change the
sign in dynamic assays. No assumption about oscillator amplitude,
timing or cell fate. Compare HES1 RNA and PTOV1 occupancy at
fixed HES5. No cytosolic TRAF6 activity assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_hes5 import empty
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Znf675Contact(PromoterBinding):
    source = (
        "Assume one nuclear factor per unoccupied accessible "
        "promoter, withholding the whole template while bound. "
        "Exclude simultaneous HES5 or PTOV1 as an occupancy "
        "proxy. Borrow NKX2-8 1 T unit capture and 2 T release."
    )


free = cell.stock(nucleus, "available_znf675", U)
held = cell.stock(nucleus, "hes1_znf675", U)
parts: tuple[Component, ...] = (
    Znf675Contact(free=free, vacant=empty, bound=held, opened=ac.opened, closed=ac.closed),
    Access(pool=free).named("znf675_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear factor pulse."),
    degradation(free, 0.1 / T, source="Borrow KLF1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
