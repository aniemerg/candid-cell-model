"""R-HSA-6784423. PMID 21998747 human HOGA structure.
Track a tetrameric cohort of previously imported matrix chains,
retaining l03_hoga1.active as competent site equivalents. Assume
four available sites per completed tetramer. No claim that dimers
are always inactive. Leave background delivery and loss intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_hoga1 import active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AldolaseAssembly(Component):
    source = (
        "Assume dimer pairing at the unit association scale of "
        "other matrix assemblies. With two U of either input, "
        "one U of pairs forms per T. Ignore dissociation and "
        "unassembled loss during this short pulse."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    pair = parameter(0.25 / (U * T), nonnegative=True)
    associate = cycle(rate=pair * chain * chain,
                      per_cycle=[spend(2, chain), form(1, dimer)])
    finish = cycle(rate=pair * dimer * dimer,
                   per_cycle=[spend(2, dimer), form(4, sites)], publish_extent=True)


chain = cell.stock(matrix, "free_matrix_hoga1", U)
dimer = cell.stock(matrix, "uncommitted_hoga1_dimer", U)
parts: tuple[Component, ...] = (AldolaseAssembly(chain=chain, dimer=dimer, sites=active),)
# Replace active sites with equal chains and compare pyruvate
# delivery to PDC with glyoxylate delivery to AGXT2. Count chain
# + 2*dimer + active after allowing for background supply and loss.
# Human hepatocyte total half-lives 183.044 and 233.55 h (PMID
# 29449567 row 7059) cannot resolve free chain or dimer turnover.
start: dict[Stock, Quantity] = {chain: 0 * U, dimer: 0 * U}
