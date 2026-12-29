"""Optional cytosolic CBLL2 competes for surface phospho-CDH1.

Q8N7E2. PMC3298002 Fig 6B supports binding of ZNF645 to
phosphorylated E-cadherin in cells. PMID 20657603 supports
E3 activity. Transfer to that bound client is a hypothesis.
Set recognition.transfer to zero to isolate binding competition
with CBLL1. No assumed coexpression outside a supplied pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_cbll1 import primed
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation

# Use one competent HYB site per encounter. Borrow FEM1A reversible
# capture and transfer scales. Stop at one donor per marked cadherin.
# Both new client states retain two tyrosine phosphates. Only bound
# holds a CBLL2 site. Compare the Hakai six-Ub product at fixed input.
active = cell.stock(cytosol, "active_cbll2_sites", U)
bound = cell.stock(cytosol, "cbll2_bound_2py_cdh1", U)
marked = cell.stock(cytosol, "cbll2_released_2py_cdh1_ub", U)
recognition = Recognition(free=active, client=primed, complexed=bound, donor=donor,
                          tagged=marked).named("cbll2_recognition")
parts: tuple[Component, ...] = (
    recognition, Access(pool=primed).named("surface_2py_cdh1_access"),
    Access(pool=bound).named("cbll2_bound_access"),
    Access(pool=active).named("cbll2_access"),
    synthesis(active, 0 * U / T, source="Restricted expression. Optional pulse only."),
    degradation(active, 0.1 / T, source="Borrow CBLL1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, marked)}
