"""PMC6126717, purified human beta-cardiac myosin fluorescent
nucleotide single-turnover phases about 0.03/s and 0.003/s. Borrow
only the tenfold ratio. Compare ATP left for SERCA at equal total
heads with different MyBP-C occupancy before thin-unit activation.
Count two heads per resting pair. Every basal event returns ADP
and Pi without consuming heads or generating a power stroke.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_myh7 import heads, folded


class RestingMyosinTurnover(Component):
    source = (
        "Identify free heads with the disordered relaxed cohort and "
        "MyBP-C-supported pairs with super-relaxed heads. Treat the "
        "existing dilute actin-dependent motor rate as an increment "
        "above basal turnover. Assume 0.007/T per available head at "
        "unit ATP, one percent of the rate at 1 U open thin units. Buffer "
        "water and protons. Paused MYL3 heads are excluded."
    )
    available: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.007 / (U * T), nonnegative=True)
    residual = parameter(0.1, nonnegative=True)
    hydrolyze = cycle(rate=activity * (available + 2 * residual * paired) * atp,
                      per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    RestingMyosinTurnover(available=heads, paired=folded, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
