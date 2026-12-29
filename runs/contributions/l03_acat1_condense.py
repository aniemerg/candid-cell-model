"""Human-GEM MAR03885 P24752 RHEA:21039. Add the reverse
of l03_acat1 cleavage using the same active matrix tetramer.
PMC5879682 introduction cites a chemical condensation equilibrium
ratio [acetoacetyl-CoA][CoA]/[acetyl-CoA]^2 of (1.1 ± 0.2)e-5.
Borrow only this dimensionless ratio, assuming common volume and
buffered matrix conditions. No substrate channeling assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_acat1 import active, branched, acetoacetyl, coa, acetyl_coa


class MatrixCondensation(Component):
    source = (
        "Match the ACAT1 KCl-reference turnover and substrate denominator "
        "for near-equilibrium dilute comparisons before allocation. "
        "Hold salt_factor at 1. Ignore acetyl-CoA saturation."
    )
    tetramer: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    ratio = parameter(0.000011, nonnegative=True)
    condense = cycle(
        rate=k * tetramer * ratio * acetyl * acetyl / ((1 * U + keto + branched) * (1 * U + free)),
        per_cycle=[spend(2, acetyl), form(1, keto), form(1, free)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    MatrixCondensation(tetramer=active, acetyl=acetyl_coa, free=coa, keto=acetoacetyl, branched=branched),
)
# At fixed acetyl supply vary HMGCS2 removal of the C4 product.
# Two thioesters become one thioester and one available CoA.
start: dict[Stock, Quantity] = {}
