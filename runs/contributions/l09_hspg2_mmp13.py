"""R-HSA-2534160. J Biol Chem PII S0021925817310633 reports
human endothelial perlecan degradation by rat MMP13. Extrapolate
susceptibility to human MMP13 on a free matrix cohort. Compare
DAG1 recruitment and separate BMP1-dependent LG3 production.
No inference of loss of every binding site after fragmentation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_mmp13 import CollagenaseThree, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerlecanDisruption(CollagenaseThree):
    source = (
        "Reserve one MMP13 per accessible core with the type II "
        "comparison rate 1/(U T), cleave at 0.2/T and return enzyme. "
        "One fragment set includes attached glycans. Assume processed "
        "material unavailable for intact matrix contacts. No free "
        "heparan sulfate or LG3 inferred."
    )


held = cell.stock(cytosol, "matrix_mmp13_perlecan", U)
fragments = cell.stock(cytosol, "matrix_mmp13_perlecan_fragment_sets", U)
parts: tuple[Component, ...] = (
    PerlecanDisruption(free=active, substrate=perlecan, held=held, product=fragments),
)
start: dict[Stock, Quantity] = {held: 0 * U, fragments: 0 * U}
