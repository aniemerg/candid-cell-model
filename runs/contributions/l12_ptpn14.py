"""Q15678 RHEA:10684, PMID 12808048. Pez/PTPN14 localizes at
contacts in confluent monolayers and dephosphorylates beta-catenin.
Assume l09_cbll1 released CTNNB1 remains junction-accessible and
one effective phosphotyrosine removal restores l06_ank3 competence.
Use a junctional pulse only. Exclude nuclear PTPN14 activity.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_cbll1 import phosphobeta
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ptprm import JunctionRecovery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Borrow the PTPRM saturable law for this independent phosphatase.
# Equal 2/T turnover and 1 U half-scale illustrate matched returns of
# the two released catenins, without implying equal measured rates.
enzyme = cell.stock(cytosol, "junction_ptpn14", U)
recovery = JunctionRecovery(receptor=enzyme, substrate=phosphobeta, adaptor=beta,
                            pi=phosphate_c).named("ptpn14_recovery")
parts: tuple[Component, ...] = (
    recovery,
    synthesis(enzyme, 0 * U / T, source="Optional junction-localized enzyme pulse."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T junctional PTPRM lifetime."),
)
# Each recovery transfers one CTNNB1 and releases one Pi. Include nuclear
# import and CDH1 reassociation in the recovered cohort balance.
start: dict[Stock, Quantity] = {enzyme: 0 * U}
