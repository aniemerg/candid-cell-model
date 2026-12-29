"""Human-GEM MAR06537 allows gross reverse transfer. P14550,
PMID 10510318 supports human glucuronate reduction, already in MIOX.
Assume reverse at 1% of the dilute forward coefficient to favour
reduction at matched substrates. This illustrative bias is not an
equilibrium measurement. Each C6 returned to the free acid competes
with CRYL1 entry and regenerates one NADPH. Protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l08_miox import akr, acid, gulonate, nadp, nadph
from runs.contributions.l09_turnover import Access


class GulonateReturn(Component):
    source = __doc__
    akr: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gulonate: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    back = parameter(0.01 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=back * akr * gulonate * nadp,
        per_cycle=[spend(1, gulonate), spend(1, nadp), form(1, acid), form(1, nadph)],
        publish_extent=True,
    )



reaction = GulonateReturn(
    akr=akr,
    acid=acid,
    gulonate=gulonate,
    nadp=nadp,
    nadph=nadph,
)
parts: tuple[Component, ...] = (reaction, Access(pool=gulonate).named("cytosolic_gulonate_access"),)
start: dict[Stock, Quantity] = {

}
