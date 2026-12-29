"""Q8WVN8, PMID 20061386. Restrict the comparison to initial E2
charging. Rehman et al. PMC10971424 observed hydroxy acceptor
activity in vitro. No identified cellular acceptor is assumed here.
Each loaded Q2 holds one Ub unavailable to the shared UBE2D and
CTLH routes, while returning UBA1. Stop interpretation before
discharge becomes appreciable. Supply no Q2 in the reference cell.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


idle = cell.stock(cytosol, "active_ube2q2", U)
charged = cell.stock(cytosol, "ube2q2_ub_thioester", U)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2q2"),
    Access(pool=idle).named("ube2q2_access"),
    synthesis(idle, 0 * U / T, source="Finite initial Q2 cohort without replacement."),
    degradation(idle, 0.1 / T, source="Borrow 10 T free E2 lifetime from the cytosolic relay."),
)
start: dict[Stock, Quantity] = {idle: 0 * U, charged: 0 * U}
