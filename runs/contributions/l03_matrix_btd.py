"""R-HSA-4167509 P43251. Matrix localization is conditional.
PMID 16150625 considers targeting predictions, insufficient to infer
active human matrix abundance. Supply no basal mitochondrial BTD.
Use only biocytin released inside the matrix, with no direct credit
to cytosolic biotin or lysine.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_aass import lysine
from runs.contributions.l03_hlcs import biotin
from runs.contributions.l09_pcc_loss import biocytin
from runs.contributions.l10_biocytin import InternalSalvage
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrixSalvage(InternalSalvage):
    source = (
        "Assume a finite accessible matrix pool with the same dilute "
        "1/(U T) slope as cytosolic BTD and excess water. No transport "
        "of the intact conjugate between these sites."
    )


active = cell.stock(matrix, "matrix_active_btd", U)
parts: tuple[Component, ...] = (
    MatrixSalvage(enzyme=active, conjugate=biocytin, vitamin=biotin, amino=lysine).named("matrix_btd_matrixsalvage"),
    degradation(active, 0.05 / T, source="Assume PCCB-like 20 T free enzyme lifetime."),
)
# Hold PCC breakdown and apo PCCA input fixed. Vary accessible BTD
# and compare HLCS adenylation and AASS entry. Six sites per retired
# PCC equal residual biocytin plus cleavage extent, returning one
# lysine and one free vitamin per site before reuse or export.
start: dict[Stock, Quantity] = {active: 0 * U}
