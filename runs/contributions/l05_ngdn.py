"""Q8NEJ9 PMID 34516797, human SSU structures distinguish
NGDN-containing pre-A1 from pre-A1* after NGDN departure.
Treat l05_processome.pre as cleavage-ready pre-A1* for this
route. One reusable NGDN allotment cycles through an optional
precursor subset. Assume initial occupancy is required only for
that subset, without assigning cleavage to neuroguidin.

Move matching pre-A1 material into pending at fixed 47S and
processome totals. Compare l04_zcchc7 spacer production and
post-A1 recovery at fixed NGDN while varying release. Include
pending and occupied in both RNA and set balances. Use a 1 T
dwell like the next cleavage, 1 T recruitment at 0.25 U free
NGDN like RRP36. Closed factor pool over this short pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_processome import pre


class NeuroguidinRelease(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    binding = parameter(4 / (U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    occupy = cycle(rate=binding * pending * free,
                   per_cycle=[move(1, pending, occupied), spend(1, free)])
    release = cycle(rate=departure * occupied,
                    per_cycle=[move(1, occupied, pre), form(1, free)], publish_extent=True)


free = cell.stock(nucleus, "free_nucleolar_ngdn", U)
pending = cell.stock(nucleus, "ssu_pending_ngdn", U)
occupied = cell.stock(nucleus, "pre_a1_with_ngdn", U)
reaction = NeuroguidinRelease(
    free=free,
    pending=pending,
    occupied=occupied,
    pre=pre,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    free: 0 * U,
    pending: 0 * U,
    occupied: 0 * U,
}
