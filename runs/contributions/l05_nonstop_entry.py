"""Q9BRX2 GO:0170011 PMID 27863242, PMC7447978 mammalian lysate
comparisons distinguish a ribosome at a truncated RNA end from
an internal collision. Use a defined capped 3'-truncated cytosolic
cohort with initiation region intact. No inference of damage from
slow elongation. One initiation per short message, no trailing queue.
Pool elongation through the final accessible codon with buffered
amino acids and elongation factors. No completed protein is credited.

Compare ordinary initiation, vacant 80S rescue and released RNA as
PELO varies. Count one ribosome and one RNA through elongation and
nonstop states. One nascent chain accompanies each arrival through
ABCE1 to splitting. Borrow translation unit initiation and 1 T
runoff scales. No extra supply of pre-stalled ribosomes."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move
from runs.contributions.l06_pelo import nonstop
from runs.contributions.translation import free


class TruncatedTranslation(Component):
    source = __doc__
    message: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    nonstop: Stock = reads_amount(U)
    initiation = parameter(1 / (U * T), nonnegative=True)
    elongation = parameter(1 / T, nonnegative=True)
    load = cycle(rate=initiation * message * free,
                 per_cycle=[move(1, message, translating), spend(1, free)],
                 publish_extent=True)
    reach_end = flow(rate=elongation * translating, source=translating,
                     target=nonstop, publish_total=True)


message = cell.stock(cytosol, "capped_truncated_coding_message", U)
translating = cell.stock(cytosol, "truncated_message_elongating_80s", U)
reaction = TruncatedTranslation(
    message=message,
    translating=translating,
    free=free,
    nonstop=nonstop,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    message: 0 * U,
    translating: 0 * U,
}
