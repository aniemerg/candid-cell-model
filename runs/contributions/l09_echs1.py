"""Carry the existing ECHS1 hydration pulse through thiolysis.

R03 P30084 GO:0004300. l10_hsd17b10 already hydrates trans-2-octenoyl
CoA and oxidizes the 3S product. Use human mitochondrial ACAA2
(UniProt P42765, EC 2.3.1.16) for the forward thiolase step, assuming
the C8 keto substrate is accessible. No additional ECHS1 supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_hsd17b10 import keto
from runs.contributions.l03_pdk4 import coa, acetyl_coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Thiolysis(Component):
    source = (
        "P42765. Assume an initial forward pulse, omitting reverse "
        "condensation. Borrow the upstream 1 U/T hydration scale at "
        "unit inputs. Keep the C6 thioester available for later use."
    )
    enzyme: Stock = reads_amount(U)
    c8: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    c6: Stock = reads_amount(U)
    c2: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    split = cycle(
        rate=activity * enzyme * c8 * free,
        per_cycle=[spend(1, c8), spend(1, free), form(1, c6), form(1, c2)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_acaa2", U)
shortened = cell.stock(matrix, "hexanoyl_coa", U)
reaction = Thiolysis(enzyme=active, c8=keto, free=coa, c6=shortened, c2=acetyl_coa)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume steady import at 1 U as for ECHS1."),
    degradation(active, 0.1 / T, source="Borrow ECHS1 mean lifetime of 10 T."),
)
# Vary l10_hsd17b10.reaction.hydration at equal octenoyl supply.
# Gross acetyl input equals split extent even as citrate synthase uses
# product. Count one CoA on each thioester plus free matrix CoA.
start: dict[Stock, Quantity] = {active: 1 * U, shortened: 0 * U}
