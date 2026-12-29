"""Q9NWZ5 isoform 1. Cytosolic UCKL1 supplement to UCK1/UCK2.

PMID 35583288 recombinant human UCKL1 reports catalytic efficiencies
1.2 and 0.7 times 10^4 per M per second for uridine and cytidine.
Preserve their ratio in the dilute limit. UniProt lists 0.034 and
0.065 µM apparent Km respectively. Use their ratio with an illustrative
1 U uridine midpoint because absolute assay scale is uncertain.
Both monophosphates feed CMPK1 using the existing salvage stocks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_nt5c3a import cytidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibopyrimidineRecovery(Component):
    source = (
        "Borrow UCK2 shared occupancy and ATP half scale. Assume "
        "permissive Mg, initial forward salvage, and 1/T uridine "
        "turnover. Relative low-load slopes set product partition."
    )
    enzyme: Stock = reads_amount(U)
    u: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * atp / (1 * U + atp)
    _scale = _capacity / (1 * U + u + (0.034 / 0.065) * c)
    uridine = cycle(
        rate=_scale * u,
        per_cycle=[move(1, u, ump), move(1, atp, adp)], publish_extent=True,
    )
    cytidine = cycle(
        rate=_scale * (0.7 / 1.2) * c,
        per_cycle=[move(1, c, cmp), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_uckl1", U)
reaction = RibopyrimidineRecovery(
    enzyme=active, u=uridine, c=cytidine, ump=ump, cmp=cytosolic_cmp, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional additional salvage pulse as for UCK2."),
    degradation(active, 0.05 / T, source="Borrow UCK1 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
