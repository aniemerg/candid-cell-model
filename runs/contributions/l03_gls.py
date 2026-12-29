"""Renal matrix context, O94925 isoform 1 (KGA), RHEA:15889.

PMID 22049910 reports apparent glutamine Km 1.9 mM for isoform 1
versus 1.4 mM for isoform 3. Use only the KGA value at an assumed
1 mM glutamine per U. Treat accessible phosphate as a retained
activator, independent of substrate affinity for this approximation.
One nitrogen stays in glutamate and one enters matrix ammonium.
EARS2 and GLUD1 see the same product. Supply matrix glutamine directly
without assigning a transporter or coexpressing hepatic CPS1 by default.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class KidneyGlutaminase(Component):
    source = (
        "Assume a 1 U phosphate midpoint and residual basal fraction "
        "0.1 for intact imported sites. Choose one turnover per T at "
        "saturation to allow comparable glutamate delivery and GLUD1 "
        "demand. Buffer water. Do not debit the glutamine tRNA stock."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    basal = parameter(0.1, within=(0, 1))
    _fraction = (basal * (1 * U) + activator) / (1 * U + activator)
    hydrolysis = cycle(
        rate=turnover * enzyme * _fraction * substrate / (1.9 * U + substrate),
        per_cycle=[spend(1, substrate), form(1, amino), form(1, nitrogen)], publish_extent=True,
    )


message = cell.stock(cytosol, "gls_kga_mrna", U)
engaged = cell.stock(cytosol, "gls_kga_ribosomes", U)
active = cell.stock(matrix, "gls_kga_sites", U)
glutamine = cell.stock(matrix, "glutamine", U)
# One catalytic subunit per completed translation. Import and association assumed fast.
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=active).named("translate_kga")
reaction = KidneyGlutaminase(enzyme=active, substrate=glutamine, activator=phosphate,
                             amino=glutamate, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    production, reaction,
    degradation(active, 0.05 / T, source="Borrow GLUD1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, active: 0 * U, glutamine: 0 * U}
