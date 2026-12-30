"""A6NK58 RHEA:17665 PMID 28757203. Select octanoyl-ACP
on the matrix side and the acceptor lysine of glycine cleavage
H protein. The product lacks the two sulfur insertions needed
for mature lipoyl GCSH. No direct activation of PDC.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mcat import free
from runs.contributions.l06_mecr import octanoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class HProteinTransfer(Component):
    source = (
        "One accessible unmodified site per imported H protein. "
        "Use low donor and acceptor occupancy and borrow MCAT "
        "transfer coefficient, 1/T per site at unit donor and "
        "LIPT2. Treat enzyme intermediate as fast. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * loaded * apo,
        per_cycle=[move(1, loaded, carrier), move(1, apo, acyl)], publish_extent=True,
    )


active = cell.stock(matrix, "active_lipt2", U)
apo = cell.stock(matrix, "apo_gcsh", U)
acyl = cell.stock(matrix, "octanoyl_gcsh", U)
route = HProteinTransfer(enzyme=active, loaded=octanoyl, carrier=free, apo=apo, acyl=acyl)
# LIPT2 (UniProt A6NK58, RHEA:17665) supplies the matrix pool read by HProteinTransfer.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "LIPT2", active, 0.05 * U / T,
    source='Balance processed matrix LIPT2 at unit abundance.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow MCAT 20 T mean lifetime."),
)
# At fixed MECR delivery compare reloading by MCAT with and without
# GCSH. Each new acylated GCSH restores one carrier with no free CoA.
start: dict[Stock, Quantity] = {active: 1 * U, apo: 0 * U, acyl: 0 * U}
start.update(expression_birth.start)
