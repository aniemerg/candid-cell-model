"""PMID 10490598. Borg1 engagement of TC10 and CDC42 requires
the CRIB domain and GTP-loaded switches. In an adipocyte pulse
with both switches accessible vary CDC42-GTP and compare exocyst
capture and GLUT4 tethering. Count one CDC42EP2 across the free
pool and either complex, and one GTP-TC10 per new complex.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdc42ep2 import EffectorBuffer, free
from runs.contributions.l01_rhoq import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TcTenAlternative(EffectorBuffer):
    source = (
        "Assume exclusive CRIB occupancy and equal illustrative "
        "1/(U T) capture and 0.5/T release to isolate competition. "
        "Assume TC10 is unavailable for Exo70 and GAP while held. "
        "No change in nucleotide state until release."
    )


bound = cell.stock(cytosol, "rhoq_gtp_cdc42ep2", U)
parts: tuple[Component, ...] = (
    TcTenAlternative(switch=active, effector=free, bound=bound),
    Access(pool=free).named("cdc42ep2_crib_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
