"""O00567 and R-HSA-6790907. In place of preassembled SNORD52
partners supply SNU13-bound RNA and free proteins. Vary NOP56 at
fixed U3, FBL and NOP58 and compare 28S Um3904 marking with U3
assembly. Both the intermediate and active SNORD52 retain one
limiting FBL and one NOP56 until the intermediate dissociates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_snord52 import partners
from runs.contributions.l06_nol11 import active as fbl, nop56
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class GuideFblLoading(Component):
    source = (
        "Borrow l06_nol11 U3 1 T unit-stock loading and 4 T residence "
        "for a box C/D guide. Resolve the existing partner set as a "
        "reversible accounting intermediate before NOP58 completion. "
        "Assembly order is provisional. Keep existing FBL catalysis."
    )
    guide: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=capture * guide * enzyme * scaffold,
                 per_cycle=[move(1, guide, loaded), spend(1, enzyme), spend(1, scaffold)],
                 publish_extent=True)
    unload = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, guide), form(1, enzyme), form(1, scaffold)])


guide = cell.stock(nucleus, "snu13_snord52", U)
parts: tuple[Component, ...] = (
    GuideFblLoading(guide=guide, enzyme=fbl, scaffold=nop56, loaded=partners),
    Access(pool=partners).named("snord52_partner_access"),
)
start: dict[Stock, Quantity] = {guide: 0 * U}
