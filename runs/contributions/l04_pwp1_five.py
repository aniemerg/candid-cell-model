"""PMC6262851. Human chromatin association and fly nutrient
responses motivate a PWP1-responsive 5S promoter subset. Assume
permissive nutrition and rapid recruitment from the nucleolar pool
to nucleoplasmic loci. Resolve exposure before GTF3A binding.
Do not specify an H4K20me3 requirement or copy a nutrient dose.

Compare 0 and 1 U occluded sites with matched PWP1 and TFIIIA.
Measure the transient PWP1 cost to Pol I exposure and downstream
5S incorporation into RPL5:RPL11. Count each promoter through
occlusion, occupancy, bare and later Pol III states. Bound PWP1
returns once per exposure and is protected from free-pool loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_pwp1 as pol1, l05_gtf3a as five
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class FiveSExposure(Component):
    source = "Assume 1 T unit capture like GTF3A, then 0.2/T opening as for saturating Pol I exposure."
    regulator: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * regulator * closed,
                 per_cycle=[move(1, closed, held), spend(1, regulator)])
    expose = cycle(rate=opening * held, per_cycle=[move(1, held, bare), form(1, regulator)],
                   publish_extent=True)


closed = cell.stock(nucleus, "occluded_5s_promoters", U)
held = cell.stock(nucleus, "pwp1_5s_promoters", U)
parts: tuple[Component, ...] = (
    Access(pool=pol1.active).named("pwp1_five_access"),
    FiveSExposure(regulator=pol1.active, closed=closed, held=held, bare=five.bare),
)
start: dict[Stock, Quantity] = {closed: 0 * U, held: 0 * U}
