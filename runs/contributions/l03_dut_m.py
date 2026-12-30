"""Human-GEM MAR04643, mitochondrial DUT-M P33316, RHEA:10249.
Follow local dUTP input only. No nuclear pool exchange or assumed
source flux. Use active sites of mature homotrimer and assume
permissive Mg, buffered water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_nt5m import dump
from runs.contributions.l03_rars2 import ppi
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDUT(Component):
    source = (
        "P33316 reports 2.5 micromolar dUTP Km for isoforms 2 and 3. "
        "Adopt the NT5M local 1 mM per U scale, hence 0.0025 U. "
        "Borrow its one turnover/T per site at saturation."
    )
    enzyme: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=k * enzyme * triphosphate / (0.0025 * U + triphosphate),
                      per_cycle=[move(1, triphosphate, product), form(1, ppi)], publish_extent=True)


dutp = cell.stock(matrix, "dutp", U)
active = cell.stock(matrix, "dut_m_sites", U)
route = MatrixDUT(enzyme=active, triphosphate=dutp, product=dump, ppi=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.005 * U / T, source="Assume balanced import and trimer assembly at 0.1 U sites."),
    degradation(active, 0.05 / T, source="Synthetic lifetime of 20 T, slow relative to turnover."),
)
# With equal dTMP input vary dUTP. Each DUT passage releases one
# PPi and a dUMP competing for NT5M. Subsequent NT5M and PPA2
# hydrolysis together return three free phosphates per deoxyuridine.
start: dict[Stock, Quantity] = {active: 0.1 * U, dutp: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=dutp).named("bl_l03_dut_m_dutp_access"),
)
