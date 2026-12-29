"""Q15120 RHEA:23052. PMID 11486000 human single-site E1
substrates in phosphate buffer show high PDK3 site 2 activity.
Choose a site 1 primed cohort with site 2 available. No claim
that PDK3 requires priming. Use PDP2 alone for this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_pdk4 import PDK4Inhibition, phosphorylated
from runs.contributions.l03_pdp2 import PDHRecovery, pdp2
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecondSite(PDK4Inhibition):
    source = (
        "Assume one accessible second site per singly inhibited PDC. "
        "Borrow PDK4 first-hit rate for PDK3 second-site sensitivity, "
        "0.3/T at 3 U ATP and 1 U matrix kinase."
    )


class PartialRecovery(PDHRecovery):
    source = (
        "PMID 14644048 mammalian PDP2c slows on multiply marked E1. "
        "Assume site 2 removed first at half the single-site rate. "
        "Water buffered. Remaining mark still prevents oxidation."
    )


active = cell.stock(matrix, "active_pdk3", U)
double = cell.stock(matrix, "pdc_e1_sites_1_and_2", U)
mark = SecondSite(kinase=active, active=phosphorylated, inactive=double, atp=atp_m, adp=adp_m)
restore = PartialRecovery(enzyme=pdp2, inhibited=double, active=phosphorylated, pi=phosphate,
                          activity=0.3465 / (U * T))
parts: tuple[Component, ...] = (
    mark, restore,
    synthesis(active, 0 * U / T, source="Optional kinase cohort without replacement."),
    degradation(active, 0.05 / T, source="Assume PDP2-like 20 T lifetime."),
)
# Compare equal initial singly inhibited PDC and ATP with and without
# PDK3. Each added ADP here equals site 2 still occupied plus Pi
# released by PartialRecovery. Only the original PDP2 exit restores PDC.
start: dict[Stock, Quantity] = {active: 0 * U, double: 0 * U}
