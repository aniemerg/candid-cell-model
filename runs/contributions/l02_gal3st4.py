"""Sulfation links core 1 site choice to the same Golgi donor as sulfatide.

R03 Q96RP7 rows 630052-55. PMID 11333265 documents C-3' sulfate
incorporation in a core 1 analog and O-glycan labeling on asialofetuin.
Use the first modification window of ST3GAL1 and GCNT1. Sulfation
uses the sialylation position. Later branching remains unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l10_st3gal1 import core1
from runs.protein_turnover import degradation, synthesis


class CoreOneSulfation(Sulfation):
    source = (
        "PMID 11333265. Borrow GAL3ST1 transfer rate of 1/T at unit "
        "stocks, subject to existing core 1 and PAPS access limits. "
        "Hold sulfated sites in the lumen over this pulse."
    )


active = golgi_stock("active_gal3st4")
modified = golgi_stock("core1_3_sulfate")
route = CoreOneSulfation(active=active, donor=paps, spent=pap, acceptor=core1, product=modified)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.02 * U / T, source="Assume balanced delivery at 1 U."),
    degradation(active, 0.02 / T, source="Use GAL3ST1 illustrative 50 T residence."),
)
# Compare sulfatide at equal positive GalCer input with and without this
# transfer. Add modified to both the core 1 site balance and total PAP yield.
start: dict[Stock, Quantity] = {active: 1 * U, modified: 0 * U}
