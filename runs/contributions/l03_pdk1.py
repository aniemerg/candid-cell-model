"""Q15118 RHEA:23052. Focus on inhibitory E1 alpha site 1.
PMID 11486000 compared recombinant human single-site substrates
in phosphate buffer and found comparable PDK1 and PDK4 rates at
site 1. Omit second hits and the PDK1-specific site 3 here.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_pdk4 import PDK4Inhibition, pdc, phosphorylated
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PDK1Inhibition(PDK4Inhibition):
    source = (
        "PDK1 associated with PDC. Borrow PDK4's illustrative 0.3/T "
        "at 3 U ATP and 1 U active kinase. Use shared active PDC "
        "allocation with SIRT4. Buffer protons."
    )


active = cell.stock(matrix, "pdc_bound_pdk1", U)
route = PDK1Inhibition(kinase=active, active=pdc, inactive=phosphorylated, atp=atp_m, adp=adp_m)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional kinase pulse, no replacement."),
    degradation(active, 0.05 / T, source="Borrow illustrative PDK4 loss scale."),
)
# With fixed PDK4 compare unit PDK1 to absence during pyruvate entry.
# Each extra inhibitory transfer makes one ADP, removes one unit of
# active PDC and supplies one unit for PDP-mediated reactivation.
start: dict[Stock, Quantity] = {active: 0 * U}
