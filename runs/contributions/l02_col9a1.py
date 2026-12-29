"""R-HSA-8944229. Assemble COL9A1, COL9A2 and COL9A3 in the ER.
PMID 3335523 mapped the chondroitin sulfate attachment on alpha2(IX)
in chick cartilage. Select human cartilage trimers with one accessible
NC3 acceptor by analogy. Count the chain set as one eligible Golgi
site on arrival. This does not imply quantitative glycan occupancy.

Borrow alpha345 net folding rate 1/(U² T) and shared COPII capacity.
Changing any one chain limits delivery to the XT-I/II pool, affecting
UDP-Xyl available to other consumers. Each export completion delivers
one potential linker, with backbone identity pooled thereafter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_xylt2 import site
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThreeCollagenChains(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * first * second * third,
                     per_cycle=[spend(1, first), spend(1, second), spend(1, third), form(1, trimer)],
                     publish_extent=True)


a1, a2, a3, folded, loaded, outbound = states = tuple(
    cell.stock(cytosol, "collagen_ix_" + label, U)
    for label in ("er_alpha1", "er_alpha2", "er_alpha3", "er_trimer", "loaded", "outbound")
)
parts: tuple[Component, ...] = (
    ThreeCollagenChains(first=a1, second=a2, third=a3, trimer=folded).named("type_ix_trimer"),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=site).named("type_ix_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
