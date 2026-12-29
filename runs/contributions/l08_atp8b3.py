"""O60423 conditional surface activity. UniProt O60423 gives inward PS
transport by similarity to mouse Q6UQ17 (PMID 14975727), opposite to the
GO:0090556 floppase wording in R03. Use the explicit reaction direction
as a hypothesis. Human surface delivery is uncertain given ER localization
in expression studies. Do not assume a CDC50A complex or basal delivery.

Supply an existing active cohort together with outer PS. Follow ATP11A
extent and inner PS accessible to ORP6/8. Each completion conserves PS
across the two leaflets and consumes one ATP. Water and H+ implicit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_atp11a import outer_ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConditionalPsFlip(Component):
    source = (
        "Borrow ATP11A synthetic 1 U PS midpoint and 1/T limiting turnover "
        "at unit ATP without PE competition. Assume both carriers can "
        "access at most twice the remaining outer PS amount per T together."
    )
    pump: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(outer, capacity=ceiling * outer, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    flip = cycle(
        rate=activity * pump * atp * outer / (outer + 1 * U),
        per_cycle=[move(1, outer, inner), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_atp8b3", U)
route = ConditionalPsFlip(pump=active, outer=outer_ps, inner=pm_ps, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Pulse scenario excludes new delivery.")
loss = degradation(active, 0.1 / T, source="Assume ATP11A scenario mean residence of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
