"""R-HSA-8942302. PMID 18164633 directly reports cleavage of
human cartilage opticin by MMP13. PMID 23845380 examined other
enzymes. Do not transfer their cut positions to MMP13. Compare
type II collagen fragment production at fixed MMP13 supply with
and without a pulse of accessible intact opticin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_mmp13 import active, CollagenaseThree
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OpticinProcessing(CollagenaseThree):
    source = (
        "Borrow type II capture 1/(U T) and processing 0.2/T. "
        "Detection by 2 h in an extract is not a turnover constant. "
        "Track one fragment set per extracellular opticin equivalent "
        "and return one MMP13 on completion."
    )


intact = cell.stock(cytosol, "matrix_intact_opticin", U)
held = cell.stock(cytosol, "matrix_mmp13_opticin", U)
fragments = cell.stock(cytosol, "matrix_mmp13_opticin_fragments", U)
parts: tuple[Component, ...] = (
    OpticinProcessing(free=active, substrate=intact, held=held, product=fragments),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (intact, held, fragments)}
