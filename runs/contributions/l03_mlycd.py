"""Human-GEM MAR04106 O95822 RHEA:18782. Follow only mature
matrix MLYCD. The existing cytosolic form and its CPT1 context
remain separate. Use the matrix ACSF3 donor and citrate synthase
acceptor pool. No free CoA release in this direction.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mcat import donor
from runs.contributions.l03_pdk4 import acetyl_coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_mlycd import BulkMalonylDecarboxylation
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDecarboxylation(BulkMalonylDecarboxylation):
    source = (
        "PMID 15003260 human recombinant Km 330 to 520 micromolar. "
        "Borrow 425 micromolar midpoint at 100 micromolar/U and "
        "one turnover/T with buffered protons as for cytosolic MLYCD."
    )


active = cell.stock(matrix, "matrix_mlycd_sites", U)
# Mathieson PMID 29449567 Data 2 row 2683, nondividing human
# hepatocytes mean of 232.574 and 282.536 h at local 10 min/T.
# Niu PMID 35579278 EV2 Tab3 row 2902 median 383000 copies per
# cell cannot resolve active fraction, ploidy or matrix quantity.
loss = 0.693147 / (257.555 * 6 * T)
parts: tuple[Component, ...] = (
    MatrixDecarboxylation(sites=active, extender=donor, acetyl=acetyl_coa, carbon=co2),
    Access(pool=donor).named("matrix_malonyl_coa_access"),
    synthesis(active, loss * (1 * U), source="Balance normalized matrix sites."),
    degradation(active, loss, source="Hepatocyte lifetime proxy above."),
)
# At fixed ACSF3 compare MCAT loading as matrix MLYCD varies.
# C3 yields C2 and CO2, retaining one CoA in the C2 thioester.
start: dict[Stock, Quantity] = {active: 1 * U}
