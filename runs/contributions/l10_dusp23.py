"""Conditional DUSP23 at epithelial contacts, Q9BVJ7 RHEA:10684.

doi:10.1038/srep27114 links DUSP23 to beta-catenin Tyr142
dephosphorylation and alpha-catenin association. Treat the CBLL1
released phospho-CTNNB1 tracer as a Tyr142-marked cohort in this
scenario, with PTPN14 also able to reset that site. Assume direct
catalysis and continued junctional accessibility after release.
One recovered CTNNB1 can rejoin CDH1 assembly or enter the nucleus.
Hepatocyte total protein copies do not specify this junctional pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_cbll1 import phosphobeta
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ptprm import JunctionRecovery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Reuse PTPN14's illustrative 1 U midpoint, 2/T maximum and one Pi
# per recovered adaptor. Sum extents for the released phosphate balance.
active = cell.stock(cytosol, "junction_dusp23", U)
recovery = JunctionRecovery(
    receptor=active, substrate=phosphobeta, adaptor=beta, pi=phosphate_c,
).named("dusp23_recovery")
parts: tuple[Component, ...] = (
    recovery,
    Access(pool=phosphobeta).named("phospho_ctnnb1_access"),
    synthesis(active, 0 * U / T, source="Optional junction-localized DUSP23 pulse."),
    degradation(active, 0.05 / T, source="Borrow PTPN14 20 T mean residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
