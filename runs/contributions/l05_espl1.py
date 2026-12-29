"""Q14674 PMID 11509732 human SCC1 cleavage and sister separation.
Follow the existing mitotic STAG2 domains after envelope breakdown.
Assume one effective RAD21 opening event per opposed domain. Both
KMN contacts survive. Count cleaved domains separately from mechanical
loss. Only accessible paired domains enter, excluding SGO1-protected
cohesion. Compare paired input to securin tagging at fixed attachment.
Use an independent active separase pulse after inhibitor release, as
the merged securin sink cannot identify liberated enzyme. Assume a
1 T cleavage time at unit enzyme versus 10 T mechanical lifetime."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l01_stag2 import paired, attached
from runs.contributions.l09_turnover import Access


class CohesinOpening(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    separate = cycle(rate=activity * active * paired,
                     per_cycle=[move(1, paired, cleaved), form(2, attached)], publish_extent=True)


active = cell.stock(cytosol, "mitotic_active_espl1", U)
cleaved = cell.stock(cytosol, "rad21_cleaved_stag2_domains", U)
reaction = CohesinOpening(
    active=active,
    cleaved=cleaved,
    paired=paired,
    attached=attached,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=paired).named("opposed_stag2_access"),
    synthesis(active, 0 * U / T, source="No continued activation in the mitotic pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T accessible lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U,
    cleaved: 0 * U,
}
