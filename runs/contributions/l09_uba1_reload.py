"""R-HSA-8852129 cytosolic handoff from doubly occupied UBA1.

PMID 6277905 and PMID 17597759 motivate a second adenylation on
the UBA1 thioester. PMID 16142244 requires E1 disengagement before
E3 transfer. Model dissociation at handoff, with no intervening
E3 access. Keep first-cycle single loading as a competing route.
The six sampled E2 alternatives are independent clients, never a
six-member complex. Compare UBE2H charging and GID commitment with
reloading disabled at equal ATP, Ub and UBE2C input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_uba1 as e1, l09_fzr1 as apc, l09_gid as gid
from runs.contributions import l09_ube2e3 as e3, l09_ube2g1 as g1, l09_ube2g2 as g2, l09_ube2q2 as q2
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicReload(Component):
    source = (
        "Assume second adenylation matches the first 0.5 T at unit "
        "substrates. ATP contributes retained AMP and released PPi. "
        "Only the thioester Ub transfers. The remaining Ub-AMP on "
        "UBA1 reenters l09_uba1 conversion, releasing AMP there."
    )
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    reload = cycle(rate=activity * single * ub * atp,
                   per_cycle=[move(1, single, double), spend(1, ub), spend(1, atp), form(1, ppi)],
                   publish_extent=True)


double = cell.stock(cytosol, "uba1_ub_thioester_ub_adenylate", U)
reload = CytosolicReload(single=e1.loaded, double=double, ub=e1.ubiquitin, atp=e1.atp_c, ppi=e1.ppi)
# Match first-cycle handoff coefficients to isolate occupancy.
partners = (
    ("ube2c", apc.ube2c, apc.charged_c), ("ube2e3", e3.idle, e3.charged),
    ("ube2g1", g1.idle, g1.charged), ("ube2g2", g2.idle, g2.charged),
    ("ube2h", gid.idle, gid.charged), ("ube2q2", q2.idle, q2.charged),
)
parts: tuple[Component, ...] = (
    reload, Access(pool=double).named("cytosolic_double_uba1_access"),
    *(E2Exchange(donor=double, acceptor=idle, released=e1.intermediate, loaded=charged)
      .named("dual_uba1_charge_" + name) for name, idle, charged in partners),
)
# Double counts once in UBA1, twice in Ub and once in adenylates.
start: dict[Stock, Quantity] = {double: 0 * U}
