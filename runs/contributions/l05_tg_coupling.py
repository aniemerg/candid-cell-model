"""MAR06794 second iodination already occurs on l06_tpo Tg.
Human Tg structure doi:10.1038/s41586-020-1995-4 supports specific
donor and acceptor pairs and proteolytic release. Endotext NBK285550
supports peroxide-dependent coupling. In a follicular cohort assume
each input site belongs to a potential pair. Approximate eligibility
by random occupancy at 1 U sites, capped by half the DIT count.
Assume one peroxide per two-electron coupling and 1/T as in TPO.
Count two sites and four iodines per coupled or internalized unit,
then one donor remnant and one T4 available to MCT8. Assume 2 T
uptake and 4 T combined lysosomal proteolysis and exit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l06_tpo import active, peroxide, dit
from runs.contributions.l01_dio3 import t4
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_zinc import lysosome


class HormoneCoupling(Component):
    source = __doc__
    coupled: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    dit: Stock = reads_amount(U)
    t4: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    processing = parameter(0.25 / T, nonnegative=True)
    _pairs = 0.5 * dit * dit / (1 * U + dit)
    couple = cycle(rate=turnover * active * _pairs / (1 * U + _pairs)
                   * peroxide / (1 * U + peroxide),
                   per_cycle=[spend(2, dit), spend(1, peroxide), form(1, coupled)],
                   publish_extent=True)
    internalize = flow(source=coupled, target=held, rate=uptake * coupled)
    release = cycle(rate=processing * held,
                    per_cycle=[spend(1, held), form(1, remnant), form(1, t4)],
                    publish_extent=True)


coupled = cell.stock(cytosol, "follicular_tg_t4_pair", U)
held = cell.stock(lysosome, "internalized_tg_t4_pair", U)
remnant = cell.stock(lysosome, "tg_donor_remnant", U)
reaction = HormoneCoupling(
    coupled=coupled,
    held=held,
    remnant=remnant,
    active=active,
    peroxide=peroxide,
    dit=dit,
    t4=t4,
)
parts: tuple[Component, ...] = (reaction, Access(pool=peroxide).named("follicular_peroxide_access"),)
start: dict[Stock, Quantity] = {
    coupled: 0 * U,
    held: 0 * U,
    remnant: 0 * U,
}
