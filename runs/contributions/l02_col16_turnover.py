"""R-HSA-2168982. Compare access to intact matrix collagen XVI.

Bedal et al., Regensburg biomedigs programme p24, reports MMP9
truncation of recombinant XVI. PMID 16754661 identifies integrin
recognition in C-terminal domains, including on a proteolytic
fragment. Only count contacts with intact immobilized trimers.
Neither loss of all integrin affinity nor release of an already
attached receptor is assumed. Fragment binding is outside this count.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col16a1 import site
from runs.contributions.l02_col5_turnover import active
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntactXVIAllocation(Component):
    source = "Allow simultaneous unit demands from alpha1beta1 and active gelatinase B."
    matrix: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(matrix, capacity=limit * matrix, grant=proportional)


class TypeXVITrim(CollagenaseThree):
    source = (
        "Borrow active MMP9 type V 1 T capture at unit inputs and "
        "5 T grouped residence. One event removes one intact trimer "
        "from this accounting. No resolved cuts or positions. Water buffered."
    )


bound = cell.stock(cytosol, "matrix_col16a1_mmp9", U)
pieces = cell.stock(cytosol, "matrix_col16a1_fragment_set", U)
parts: tuple[Component, ...] = (
    IntactXVIAllocation(matrix=site),
    TypeXVITrim(free=active, substrate=site, held=bound, product=pieces),
)
# Compare intact XVI adhesion at equal alpha1beta1 and differing MMP9.
# Include bound once in enzyme counts. Bound and pieces both count
# three COL16A1 chain equivalents. Neither consumes receptor or talin.
start: dict[Stock, Quantity] = {bound: 0 * U, pieces: 0 * U}
