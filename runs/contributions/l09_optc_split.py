"""R-HSA-8940554. PMID 23845380 compares human cartilage extract
and recombinant opticin. MMP2 and MMP7 were efficient on the
recombinant form and both separated the glycosylated and LRR
regions. Pool products by domain content only. Compare intact
opticin left for MMP13 and MMP7 available for cadherin shedding.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mmp7 import active as seven
from runs.contributions.l02_mmp15 import active as two
from runs.contributions.l09_optc import intact
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OpticinDomainCut(AggrecanCollagenase):
    source = (
        "Assume equal access to free opticin and borrow MMP13 "
        "capture 1/(U T), processing 0.2/T. No ranking against "
        "MMP13 as the comparative panel omitted it. Account one "
        "of each domain per initial cut and return the protease."
    )


gelatinase = cell.stock(cytosol, "matrix_mmp2_opticin", U)
matrilysin = cell.stock(cytosol, "matrix_mmp7_opticin", U)
glyco = cell.stock(cytosol, "matrix_opticin_glycosylated_fragment", U)
lrr = cell.stock(cytosol, "matrix_opticin_lrr_fragment", U)
parts: tuple[Component, ...] = (
    Access(pool=intact).named("matrix_opticin_access"),
    Access(pool=seven).named("pericellular_mmp7_access"),
    *(OpticinDomainCut(enzyme=e, substrate=intact, bound=h, residual=glyco, released=lrr).named(label)
      for label, e, h in (("opticin_mmp2", two, gelatinase), ("opticin_mmp7", seven, matrilysin))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gelatinase, matrilysin, glyco, lrr)}
