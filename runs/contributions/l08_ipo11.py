"""Class III E2 import competes for cytosolic UBA1 and nuclear Ran.

Q9UI26, PMIDs 11032817 and 15545318. Use human UBE2E2 and require
its ubiquitin thioester before IPO11 recognition. Compare nuclear
delivery and XPOT loading at equal UBA1 substrate pulse and different
receptor amounts. Hold the thioester intact through import. Leave
nuclear ubiquitin transfer outside this cargo pulse.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DirectImport(Component):
    source = (
        "One receptor per cargo and one nuclear Ran-GTP per release. "
        "Assume 1 T capture and passage at unit partners, as in KPNA1 "
        "import. Stop before receptor recycling and cargo discharge."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * receptor * cargo,
                 per_cycle=[spend(1, receptor), move(1, cargo, bound)])
    release = cycle(rate=transit * bound * ran,
                    per_cycle=[move(1, bound, delivered), move(1, ran, returning)],
                    publish_extent=True)


receptor, idle, charged, bound = (
    cell.stock(cytosol, name, U) for name in
    ("ipo11", "ube2e2", "ube2e2_ub", "ipo11_ube2e2_ub")
)
delivered = cell.stock(nucleus, "ube2e2_ub", U)
returning = cell.stock(nucleus, "ipo11_ran_gtp", U)
charge = E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2e2")
route = DirectImport(receptor=receptor, cargo=charged, bound=bound, ran=ran_gtp,
                     delivered=delivered, returning=returning).named("ipo11_import")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    charge, route,
    synthesis(idle, 0 * U / T, source="Supply free E2 only for the optional pulse."),
    degradation(idle, 0.1 / T, source="Assume 10 T idle lifetime as for UBA1."),
    SharedDraw(pool=idle).named("cytosol_ube2e2_shared_draw"),
)
# Count one ubiquitin each in charged, bound and delivered, and one IPO11
# in each of receptor, bound and returning. Assume stable loaded forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, idle, charged, bound, delivered, returning)}
