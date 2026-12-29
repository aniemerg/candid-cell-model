"""Q32P41 RHEA:36899 PMID 26189817. Human fibroblast measurements
support mitochondrial Leu(CUN) tRNA G37 modification. Keep this pool
separate from Leu(UUR) and cytosolic Phe. Assume a fraction of the
common free TRMT5 supply remains import competent. No second synthesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l06_trmt5 import Trm5Methylation, active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Trm5Import(Component):
    source = (
        "Use a dilute unsaturated import approximation. Assume 0.025/T "
        "delivery including import competence and refolding, one quarter "
        "of the cytosolic loss coefficient. No import of RNA-bound TRMT5."
    )
    available: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    delivery = parameter(0.025 / T, nonnegative=True)
    translocate = flow(source=available, target=imported, rate=delivery * available,
                       publish_total=True)


class MatrixTrm5(Trm5Methylation):
    source = (
        "PMID 26189817. Borrow cytosolic TRMT5 transfer coefficient "
        "0.5/(U² T) and 2 T release delay for matrix Leu(CUN). "
        "Use matrix SAM and return SAH locally."
    )


enzyme, bare, bound, marked = (
    cell.stock(matrix, name, U) for name in (
        "matrix_trmt5", "mt_leu_cun_g37", "trmt5_bound_mt_leu_cun", "mt_leu_cun_m1g37",
    )
)
parts: tuple[Component, ...] = (
    Trm5Import(available=active, imported=enzyme),
    MatrixTrm5(free=enzyme, precursor=bare, retained=bound, product=marked, donor=sam, spent=sah),
    degradation(enzyme, 0.1 / T, source="Borrow cytosolic TRMT5 free lifetime."),
)
# At fixed supply vary import and compare Phe release into TYW1.
# Matrix SAH production counts both bound and released marked Leu.
start: dict[Stock, Quantity] = {x: 0 * U for x in (enzyme, bare, bound, marked)}
