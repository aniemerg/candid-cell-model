"""Q8TEV9. doi:10.1038/s41467-021-24081-0 reports comparable
in vitro ARF1, ARF5 and ARF6 GAP activity and resolves SMCR8 as
the catalytic partner. Assume the nonlysosomal complex can visit
the cytosolic membrane face. Occupied enzyme cannot act on ARF1 or
be captured by PQLC2 until released. Compare AP2 recruitment and
integrin uptake with fixed GTPase totals. Count each encounter in
the GAP and respective ARF-GTP balances until hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import gap
from runs.contributions.l11_iqsec1 import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmcrCatalysis(Component):
    source = (
        "Borrow 0.5/(U T) effective low-load encounter from l11_arf1 "
        "for both surface substrates. Assume committed encounters "
        "complete in 1 T. Return GDP-bound ARF and one phosphate. "
        "Water buffered. Existing effective resets are background."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=capture * enzyme * substrate,
                   per_cycle=[move(1, substrate, occupied), spend(1, enzyme)])
    hydrolyze = cycle(rate=turnover * occupied,
                      per_cycle=[move(1, occupied, product), form(1, enzyme), form(1, pi)],
                      publish_extent=True)


five = cell.stock(cytosol, "smcr8_c9orf72_wdr41_arf5_gtp", U)
six = cell.stock(cytosol, "smcr8_c9orf72_wdr41_arf6_gtp", U)
parts: tuple[Component, ...] = (
    SmcrCatalysis(enzyme=gap, substrate=gtp, occupied=five, product=gdp, pi=phosphate_c).named("smcr8_arf5"),
    SmcrCatalysis(enzyme=gap, substrate=active, occupied=six, product=mobile, pi=phosphate_c).named("smcr8_arf6"),
)
start: dict[Stock, Quantity] = {five: 0 * U, six: 0 * U}
