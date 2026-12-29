"""Reactome 99 R-HSA-9998020, HYDIN on C2b. PMID 35578023 for
central-pair architecture. Q9HAQ2 lists HYDIN interaction by similarity.
Resolve the KIF9-positive subset only. Assume a single HYDIN set can
dock on either C2a background and dissociates before KIF9 is released.
Neither an obligatory biological order nor altered motor activity is
established. Borrow central-contact kinetics and unchanged spoke
positioning capacity on both newly distinguished states.

Compare free motor and total assisted spoke insertion at fixed KIF9
while changing HYDIN supply. Add both new assist and old assist extents.
Each occupied segment retains one HYDIN, KIF9, SPAG16, SPAG6, SPAG17
set and two cargo units. The second also retains its C2a set.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_c2a import CentralAccess, CentralContact
from runs.contributions.l01_kif9 import DistalPositioning, first, second
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ccdc39 import aligned, incoming, vacancy
from runs.contributions.l12_spokes import spokes
from runs.nuclear_inventory import cell


class C2bDocking(CentralContact):
    source = __doc__


hydin = cell.stock(cilium, "available_hydin_sets", U)
bc = cell.stock(cilium, "spag17_c2b_c2c", U)
abc = cell.stock(cilium, "spag17_c2a_c2b_c2c", U)
parts: tuple[Component, ...] = (
    C2bDocking(segment=first, partner=hydin, complex_pool=bc).named("dock_c2b"),
    C2bDocking(segment=second, partner=hydin, complex_pool=abc).named("dock_c2b_with_c2a"),
    CentralAccess(pool=first).named("hydin_c2c_access"),
    CentralAccess(pool=second).named("hydin_c2ac_access"),
    CentralAccess(pool=hydin).named("hydin_access"),
    DistalPositioning(first=bc, second=abc, site=aligned, cargo=incoming,
                      installed=spokes, open_arm=vacancy, atp=atp_c,
                      adp=adp_c, pi=phosphate_c).named("hydin_assisted_positioning"),
)
start: dict[Stock, Quantity] = {hydin: 0 * U, bc: 0 * U, abc: 0 * U}
