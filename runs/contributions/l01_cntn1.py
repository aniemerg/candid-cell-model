"""R-HSA-373706. PMID 14567914, axoglial F3 trans interaction and
gamma-secretase-dependent NICD nuclear entry. Compare JAG1 capture
and APH1A input with varying axonal CNTN1 at fixed surface NOTCH1.
Count contact once in receptor and site totals until S2 returns site
and splits receptor into ectodomain and stub. Stop before inferring
Deltex-dependent fate from the common NICD pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cntn6 import ContactinProcessing
from runs.contributions.l05_mir449 import surface, adam10, shed, stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class F3Processing(ContactinProcessing):
    source = ("Borrow CNTN6 unit capture, 2 T dwell and 1 T cleavage "
              "at unit ADAM10. Assume same S2 protease and reusable GPI "
              "contact. No DTX4 requirement inferred from Delta uptake.")


site = cell.stock(cytosol, "opposing_cntn1", U)
bound = cell.stock(cytosol, "cntn1_notch1_contact", U)
parts: tuple[Component, ...] = (
    F3Processing(site=site, receptor=surface, bound=bound, enzyme=adam10,
                 outside=shed, remaining=stub),
    Access(pool=bound).named("cntn1_notch1_access"),
)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U}
