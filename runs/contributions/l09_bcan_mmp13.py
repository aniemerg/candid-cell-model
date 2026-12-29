"""R-HSA-3791149. PMID 10986281 identifies a preferred MMP13
cut in the central brevican domain distinct from the ADAMTS cut.
Resolve that initial split only. At fixed extracellular brevican
compare occupied ADAMTS5 with and without MMP13. Sum free BCAN,
both enzyme complexes and both amino fragments for input recovery.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_bcan import bcan
from runs.contributions.l02_mmp13 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MmpBrevicanCleavage(AggrecanCollagenase):
    source = (
        "Assign the same 1/(U T) capture and 0.2/T cleavage as for "
        "MMP13 on aggrecan. Relative preference unresolved. This free "
        "substrate carries no HA or link protein."
    )


held = cell.stock(cytosol, "matrix_mmp13_bcan", U)
amino = cell.stock(cytosol, "matrix_mmp_bcan_n_fragment", U)
carboxyl = cell.stock(cytosol, "matrix_mmp_bcan_c_fragment", U)
parts: tuple[Component, ...] = (
    MmpBrevicanCleavage(enzyme=active, substrate=bcan, bound=held, residual=amino, released=carboxyl),
    Access(pool=bcan).named("soluble_bcan_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, amino, carboxyl)}
