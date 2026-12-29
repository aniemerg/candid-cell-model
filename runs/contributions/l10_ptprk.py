"""Q15262 RHEA:10684. PMID 30924770 identifies p120-catenin as a
PTPRK substrate in epithelial contacts. Assume the CBLL1-released tracer
remains near that contact with one accessible PTPRK-sensitive pTyr.
Use the same recovery law and initial receptor scale as PTPRM in this
coexpression scenario. Relative catalytic efficiency is unknown.
Count both recovery extents for the return of free CTNND1 and phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_p120 import p120
from runs.contributions.l09_cbll1 import phosphop120
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ptprm import JunctionRecovery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "junction_active_ptprk", U)
recovery = JunctionRecovery(
    receptor=active, substrate=phosphop120, adaptor=p120, pi=phosphate_c,
).named("ptprk_recovery")
parts: tuple[Component, ...] = (
    recovery,
    Access(pool=phosphop120).named("phospho_ctnnd1_access"),
    synthesis(active, 0.05 * U / T, source="PMID 30924770. Assume stable contact delivery."),
    degradation(active, 0.05 / T, source="Borrow 20 T active lifetime from PTPRM."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
