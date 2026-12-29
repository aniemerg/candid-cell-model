"""R-HSA-8852130. A second ubiquitin remains on nuclear UBA1.

PMID 8010951 supports the nuclear pool. PMID 16142244 motivates
disengagement before downstream ligation. Select the UBE2A and
UBE2E1 alternatives with resident discharged pools. Leave mitotic
cytosolic UBE2C/S and already charged imported UBE2E3 separate.
Compare H2B and H2A marking at equal input with and without reloading.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_ube2a as rad, l09_ube2e1 as prc
from runs.contributions.l09_uba1_reload import CytosolicReload
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NuclearReload(CytosolicReload):
    source = (
        "Borrow second adenylation stoichiometry and 0.5 T unit "
        "delay from the cytosolic branch. Use the same rapid Ub, "
        "ATP and PPi exchange as nuclear first loading. Return the "
        "retained adenylate to l09_ube2a for subsequent AMP release."
    )


double = cell.stock(nucleus, "uba1_ub_thioester_ub_adenylate", U)
reload = NuclearReload(single=rad.thioester, double=double, ub=rad.ubiquitin,
                       atp=rad.atp_c, ppi=rad.ppi)
parts: tuple[Component, ...] = (
    reload, Access(pool=double).named("nuclear_double_uba1_access"),
    E2Exchange(donor=double, acceptor=rad.free, released=rad.adenylate,
               loaded=rad.charged).named("dual_uba1_charge_ube2a"),
    E2Exchange(donor=double, acceptor=prc.idle, released=rad.adenylate,
               loaded=prc.charged).named("dual_uba1_charge_ube2e1"),
)
# Count one UBA1, two ubiquitins and one retained AMP per double.
start: dict[Stock, Quantity] = {double: 0 * U}
