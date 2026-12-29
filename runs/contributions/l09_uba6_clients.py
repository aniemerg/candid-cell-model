"""Reactome R-HSA-8852127 and R-HSA-8852061 cytosolic alternatives.

Jin et al. PMID 17597759 Fig 3 screened E2 charging in vitro.
Use curated membership for E3 and G2 paralogs. Their relative access
in cells is unknown. Assume both encounter the soluble UBA6 pool
at the UBA1 comparison rate (2/T at unit E1). In particular assume
free ER-facing G2 is accessible before recruitment. At fixed USE1
and UBA6-double input compare import through E3 against HRD1 transfer
through G2. Each route leaves the second Ub as E1-bound adenylate.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions import l09_uba6 as e1, l09_ube2e3 as e3, l09_ube2g2 as g2
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access


parts: tuple[Component, ...] = (
    Access(pool=e1.double).named("uba6_double_access"),
    *(E2Exchange(donor=e1.double, acceptor=client.idle, released=e1.intermediate,
                 loaded=client.charged).named("uba6_charge_" + name)
      for name, client in (("ube2e3", e3), ("ube2g2", g2))),
)
start: dict[Stock, Quantity] = {}
