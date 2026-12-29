"""RRP1-assisted separation of the two coding regions of pre-rRNA.

P56182 GO:0005730 and GO:0030688 place RRP1 in the nucleolus and
pre-SSU particles. Human HeLa depletion and rescue, Nucleic Acids Res
43 (2015) 5524, https://academic.oup.com/nar/article/43/11/5524/1175132,
support participation at ITS1 site 2. Treat RRP1 as facilitating access
to the cleavage machinery, without assigning it nuclease activity.

Coarse-grain the route that separates after early 5' processing into
a second exit from post-A1. Other processing orders remain implicit in
basal release. Each exit returns exactly one processome set and one of
each rRNA region. Only the existing supply component can mature a 40S.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions import l05_processome as ss
from runs.nuclear_inventory import nucleus


class SiteTwo(Component):
    source = (
        "P56182 and NAR 43:5524. At 0.25 U RRP1 assume assistance adds "
        "half the basal 1/T rate. Limit combined exits to twice basal."
    )
    factor: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    assist = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(post, capacity=ceiling * post, grant=proportional)
    separate = cycle(
        rate=assist * factor * post,
        per_cycle=[spend(1, post), form(1, available), form(1, immature), form(1, remainder)],
        publish_extent=True,
    )


rrp1 = cell.stock(nucleus, "nucleolar_rrp1", U)
site_two = SiteTwo(factor=rrp1, post=ss.post, available=ss.available,
                   immature=ss.immature, remainder=ss.remainder)
supply = synthesis(rrp1, 0.025 * U / T, source="Assume steady production and import at 0.25 U.")
loss = degradation(rrp1, 0.1 / T, source="Assume lifetime ten times the basal remodeling time.")
parts: tuple[Component, ...] = (supply, loss, site_two)
start: dict[Stock, Quantity] = {rrp1: 0.25 * U}
