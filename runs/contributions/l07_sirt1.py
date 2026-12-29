"""Reopen H4K16 sites for the existing writer with a finite NAD+ supply.

R03 Q96EB6, GO:0046970 definition and IDA 606653 give the reaction.
Nuclear localization is supported by IDA 606863. Access to the same H4
cohort, mass action, rate and amounts are illustrative. Water is buffered.
The nuclear NAD+ cohort starts oxidized, with products counted from this
interval onward. NAD exchanges with cytosol in l07_nad_pore and is shared with salvage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_h4 import h4k16_ac, h4k16_free
from runs.nuclear_inventory import cell, nucleus


class H4K16Turnover(Component):
    source = "Q96EB6 SIRT1, GO:0046970 (PMID:15469825)."
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acetyl_product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    erase = cycle(
        rate=activity * enzyme * modified * cofactor,
        per_cycle=[
            spend(1, modified), spend(1, cofactor), form(1, available),
            form(1, released), form(1, acetyl_product),
        ],
    )


sirt1 = cell.stock(nucleus, "sirt1", U)
nad = cell.stock(nucleus, "h4_nad_plus", U)
nicotinamide = cell.stock(nucleus, "h4_nicotinamide", U)
acetyl_adpr = cell.stock(nucleus, "h4_acetyl_adp_ribose", U)
start: dict[Stock, Quantity] = {
    sirt1: 1 * U, nad: 1 * U, nicotinamide: 0 * U, acetyl_adpr: 0 * U,
}
turnover = H4K16Turnover(
    enzyme=sirt1, modified=h4k16_ac, available=h4k16_free,
    cofactor=nad, released=nicotinamide, acetyl_product=acetyl_adpr,
)
parts: tuple[Component, ...] = (turnover,)
