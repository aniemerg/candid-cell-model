"""R-HSA-1564120. Free type VII can bind laminin-332 or collagenases.

PMID 2537292 found similar apparent Km but faster turnover by human
skin gelatinase than interstitial collagenase. Assign MMP2 and MMP1
respectively, extrapolating to the accessible processed dimer cohort.
Retain distinct fragment sets, each with six COL7A1 chain equivalents.
Already anchored dimers must return to the free pool before capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col7a1 import mature
from runs.contributions.l02_mmp1 import active as mmp1
from runs.contributions.l02_mmp2_iv import BasementCollagenTurnover
from runs.contributions.l02_mmp15 import active as mmp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DimerAccess(Component):
    source = "Allow three unit demands for laminin and both collagenases."
    dimer: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(dimer, capacity=limit * dimer, grant=proportional)


class DimerTurnover(BasementCollagenTurnover):
    source = (
        "Use 0.5/T off and 0.1/T slow cut as for native IV, with "
        "illustrative fivefold faster MMP2 turnover. Set association "
        "to give the same apparent (off + cut)/on of 1 U before "
        "allocation. Use existing shared enzyme limits. Buffer water."
    )


held1, held2, pieces1, pieces2 = states = tuple(
    cell.stock(cytosol, "matrix_col7_" + label, U)
    for label in ("bound_mmp1", "bound_mmp2", "mmp1_pieces", "mmp2_pieces")
)
parts: tuple[Component, ...] = (
    DimerAccess(dimer=mature),
    DimerTurnover(enzyme=mmp1, substrate=mature, held=held1, product=pieces1,
                  capture=0.6 / (U * T)).named("mmp1_type_vii"),
    DimerTurnover(enzyme=mmp2, substrate=mature, held=held2, product=pieces2,
                  turnover=0.5 / T).named("mmp2_type_vii"),
)
# Compare anchoring contact at equal active MMP1 or MMP2 input.
# Count free, laminin-bound, held and fragmented dimers. Include
# one enzyme in each held state. NC2 fragments remain separate.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
