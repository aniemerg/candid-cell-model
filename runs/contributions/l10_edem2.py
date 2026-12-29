"""ER quality control before Golgi escape.

R-HSA-901074 B branch. PMID 32065582 shows M9 to M8B cleavage by
purified human HCT116 EDEM2–TXNDC11 complex. Count mature disulfide-linked
complexes at the ER lumen boundary as in l02_man1b1. Leave MAN1B1 at
Golgi per PMID 34698634. Supply only persistently misfolded, deglucosylated
resident M9 clients outside the pooled OST-B pulse. After trimming they
join the same luminal M8B stock as returned clients. The existing second
cut supplies OS9 and XTP3B. Each cut yields one free mannose with water
buffered, preserving nine mannose units through the two cuts to M7A.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_man1b1 import MannoseCut, er_sugar, returned
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "er_edem2_txndc11", U)
resident = cell.stock(cytosol, "er_resident_m9_quality_control", U)
# Borrow the low-load mannose hydrolysis coefficient of 1/(U T).
trim = MannoseCut(
    enzyme=active, substrate=resident, product=returned, mannose=er_sugar,
).named("resident_m9_to_m8b")
parts: tuple[Component, ...] = (
    trim,
    synthesis(active, 0.1 * U / T, source="Assume assembly balances loss at 1 U as for MAN1B1."),
    degradation(active, 0.1 / T, source="Borrow MAN1B1 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, resident: 0 * U}
