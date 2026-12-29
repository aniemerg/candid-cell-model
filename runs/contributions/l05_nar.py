"""MAR04253 RHEA:25569. Q9NWW6 human NMRK1 apparent Km 0.051 mM
with ATP. Use 100 micromolar/U from NaR phosphorolysis and borrow
NMRK2 1 U ATP midpoint and 1/T maximal turnover. Assume low NR
competition, buffered Mg and rapid nuclear exchange of NaMN as
in NAPRT. Each intact NaR salvaged retains its own ribose and
uses one ATP. Compare PRPP use by NAPRT and NMNAT1 delivery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l03_nqo2 import kinase, atp_c, adp_c
from runs.contributions.l10_nmnat1 import namn
from runs.contributions.l10_pnp_nar import nar
from runs.contributions.l09_turnover import Access


class NicotinateRibosideSalvage(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    nar: Stock = reads_amount(U)
    namn: Stock = reads_amount(U)
    atp_c: Stock = reads_amount(U)
    adp_c: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.51 * U, within=(0.001, 1000))
    charge = cycle(
        rate=turnover * kinase * nar / (half + nar) * atp_c / (1 * U + atp_c),
        per_cycle=[spend(1, nar), spend(1, atp_c), form(1, namn), form(1, adp_c)],
        publish_extent=True,
    )



reaction = NicotinateRibosideSalvage(
    kinase=kinase,
    nar=nar,
    namn=namn,
    atp_c=atp_c,
    adp_c=adp_c,
)
parts: tuple[Component, ...] = (reaction, Access(pool=nar).named("nicotinate_riboside_access"),)
start: dict[Stock, Quantity] = {

}
