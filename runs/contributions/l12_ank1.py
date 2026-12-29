"""Erythroid band 3 retention, P16157 GO:0030507 and GO:0044325.

doi:10.1038/280468a0, human erythrocyte membrane extracts: linked band 3
was 10–15% of total, 1:1 with ankyrin. Borrow 0.125 U available ANK1
per 1 U band 3 as an illustrative capacity ceiling, not the equilibrium
fraction in intact cells. Count membrane clients by cytosolic face.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adducin import junction, protected
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BandThreeRetention(Component):
    source = (
        "Use both open and capped spectrin-actin junctions as a proxy for "
        "assembled skeleton. Assume spare ankyrin docking sites distinct "
        "from actin contacts. Lump both binding steps, with 1 T capture "
        "at unit inputs and 5 T residence. Mobile means untethered."
    )
    open_junction: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    anchor = cycle(rate=capture * (open_junction + capped) * adapter * client,
                   per_cycle=[spend(1, adapter), spend(1, client), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, adapter), form(1, client)])


ank = cell.stock(cytosol, "ank1_available", U)
mobile = cell.stock(cytosol, "mobile_slc4a1", U)
anchored = cell.stock(cytosol, "ank1_slc4a1_tethered", U)
retention = BandThreeRetention(open_junction=junction, capped=protected, adapter=ank,
                               client=mobile, bound=anchored)
parts: tuple[Component, ...] = (
    retention,
    # Tethering here and the CA2 metabolon of l08_slc4a1_metabolon
    # both draw on the untethered band 3, so the owner publishes one
    # allocation for it.
    Access(pool=mobile).named("mobile_slc4a1_access"),
)
# Add 1 U mobile and 0.125 U ank to the spectrin scenario. No erythroid pulse by default.
start: dict[Stock, Quantity] = {ank: 0 * U, mobile: 0 * U, anchored: 0 * U}
