"""Human-GEM MAR08432 Q9UL12. Select THF capture of the
remaining sarcosine methyl group after DMGDH. Follow two
one-electron ETF acceptors for reoxidation of enzyme-bound FAD.
Retain FAD with SARDH. No cytosolic GNMT transport assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_aadat import glycine
from runs.contributions.l09_dmgdh import DimethylglycineOxidation, sarcosine, thf, methylene
from runs.contributions.l10_etf import oxidized, radical
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SarcosineOxidation(DimethylglycineOxidation):
    source = (
        "Borrow DMGDH 0.2/(U³ T) dilute coefficient for the "
        "THF-coupled branch only. Buffer protons and water."
    )


active = cell.stock(matrix, "active_sardh", U)
# PMID 29449567 Data 2 row 6518. Mean primary nondividing
# hepatocyte half-life at assumed 10 min/T. Total counts from
# PMID 35579278 do not establish the loaded enzyme fraction.
loss = 0.693147 / (319.555 * 6 * T)
parts: tuple[Component, ...] = (
    SarcosineOxidation(enzyme=active, donor=sarcosine, product=glycine,
                       folate=thf, loaded=methylene, acceptor=oxidized, reduced=radical),
    synthesis(active, loss * (1 * U), source="Assume balanced import and FAD loading at unit sites."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Two THF-coupled demethylations per DMG yield two C1 units
# for MTHFD2L and four ETF radicals. Glycine can enter ALAS1.
start: dict[Stock, Quantity] = {active: 1 * U}
