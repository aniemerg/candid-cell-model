"""Q9BRU9, Nucleic Acids Res 45:4796 (2017). Human UTP23
binds UTP24 and participates in ES6 remodeling. Assume a selected
post-A0 cohort with U17 and DDX52 permissive can engage UTP23
before UTP24 loading. Release UTP23 at handoff. Do not assign
a second cleavage or resolve the precise PIN-domain chemistry.

Vary UTP23 at fixed UTP24. Compare occupied RNA, delay to NGDN
recruitment and A1 fragment formation against direct loading.
Each occupied state holds one precursor with both RNA coding
regions. Borrow 1 T association at unit UTP23 and the existing
UTP24 encounter at 0.25 U factor. Closed UTP23 pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_utp3_spacer import waiting, nuclease, pending
from runs.contributions.l09_turnover import Access


class Es6Residence(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(4 / (U * T), nonnegative=True)
    hold = cycle(rate=bind * waiting * free,
                 per_cycle=[move(1, waiting, occupied), spend(1, free)])
    handoff = cycle(rate=recruit * occupied * nuclease,
                    per_cycle=[move(1, occupied, pending), spend(1, nuclease), form(1, free)],
                    publish_extent=True)


free = cell.stock(nucleus, "available_utp23", U)
occupied = cell.stock(nucleus, "utp23_post_a0", U)
reaction = Es6Residence(
    free=free,
    occupied=occupied,
    waiting=waiting,
    nuclease=nuclease,
    pending=pending,
)
parts: tuple[Component, ...] = (reaction, Access(pool=waiting).named("utp23_entry_choice"),)
start: dict[Stock, Quantity] = {
    free: 0 * U,
    occupied: 0 * U,
}
