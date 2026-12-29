"""R-HSA-8848993, PMID 16179349. Apply Y440-sensitive nuclear
exclusion to the resolved triple-marked cohort. Model redistribution
without specifying a transport receptor. PMID 10913193 supports
SH2/SH3 recognition by Sik/BRK. Assume phosphorylated Sam68 remains
able to rebind nuclear PTK6 before exit. The complex masks the
exportable fraction until dissociation. No additional phosphorylation,
RNA binding or cytosolic signaling assigned.

At matched kinase and triply phosphorylated inputs compare fast
and slow redistribution for free PTK6 available to SFPQ. Bound and
cytosolic Sam68 retain all three phosphates. Count rebound once
in the nuclear kinase balance and once in the Sam68 balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_sam68_py as prior
from runs.contributions.l04_sfpq import SfpqRedistribution
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Sam68Exit(SfpqRedistribution):
    source = "Borrow SFPQ redistribution time 2 T. Compare 0.1 and 0.5/T."


rebound = cell.stock(nucleus, "ptk6_sam68_py3", U)
distal = cell.stock(cytosol, "redistributed_sam68_py3", U)
parts: tuple[Component, ...] = (
    Access(pool=prior.marked).named("sam68_py3_access"),
    # Match unmarked docking and dissociation, 2/(U T) and 0.5/T.
    CapPartner(cap=prior.marked, partner=prior.substrate.kinase, occupied=rebound).named("ptk6_rebind"),
    Sam68Exit(nuclear=prior.marked, distal=distal),
)
start: dict[Stock, Quantity] = {rebound: 0 * U, distal: 0 * U}
