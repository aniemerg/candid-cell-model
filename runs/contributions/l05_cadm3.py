"""R-HSA-420586 PMID 15741237 supports calcium-independent
Necl-1 (CADM3) to Necl-2 (CADM1) trans adhesion. Model CADM1 on
the shared cell and finite opposing CADM3 contacts as a boundary
input. Assume preorganized patches and one newly accessible CADM1
tail per stable pair. Borrow 1 T encounter at unit partners from
FARP1 recruitment. No detachment over this short comparison.
Use no preclustered input when counting opposing sites across
free, clustered and FARP1-occupied states. Compare RAC1 activation
as either surface partner limits capture."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l12_farp1 import tails


class SynCamContact(Component):
    source = __doc__
    surface: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    tails: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    cluster = cycle(rate=association * surface * opposing,
                    per_cycle=[move(1, surface, tails), spend(1, opposing)],
                    publish_extent=True)


surface = cell.stock(cytosol, "unclustered_surface_cadm1", U)
opposing = cell.stock(cytosol, "opposing_cadm3", U)
reaction = SynCamContact(
    surface=surface,
    opposing=opposing,
    tails=tails,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    surface: 0 * U,
    opposing: 0 * U,
}
