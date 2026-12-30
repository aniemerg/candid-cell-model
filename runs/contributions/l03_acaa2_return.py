"""R-HSA-8874745 P42765. Test the condensation direction for
the same C8/C6 pair as l09_echs1. Select matrix tetrameric ACAA2
capacity and leave C4 condensation to ACAT1. No new enzyme source.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_echs1 import active, shortened, keto, acetyl_coa, coa


class ReturnToC8(Component):
    source = (
        "Reverse the existing dilute thiolysis stoichiometry. "
        "Assume a tenfold smaller coefficient to favor cleavage "
        "at matched unit inputs. No measured equilibrium inferred. "
        "Assume low overall occupancy across chain lengths."
    )
    enzyme: Stock = reads_amount(U)
    c6: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    c8: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    k = parameter(0.1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ACAA2 P42765, human apparent Km 250 uM for acetyl-CoA, PMID 25478839.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_acaa2_acetyl = parameter(2.5 * U, within=(1e-8, 100000))
    condense = cycle(rate=(k * enzyme * c6 * acetyl)
                 * apparent_acaa2_acetyl / (apparent_acaa2_acetyl + acetyl),
                     per_cycle=[spend(1, c6), spend(1, acetyl), form(1, c8), form(1, free)],
                     publish_extent=True)


parts: tuple[Component, ...] = (
    ReturnToC8(enzyme=active, c6=shortened, acetyl=acetyl_coa, c8=keto, free=coa),
)
# At fixed C6 vary PDC-derived acetyl-CoA. Compare availability
# to ACOT9 and citrate synthase. Subtract condensation from
# thiolysis extent for net C2 output. Each direction preserves
# eight carbons and two CoA equivalents including unesterified CoA.
start: dict[Stock, Quantity] = {}
