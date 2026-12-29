"""Q8TB92 RHEA:24404. PMID 22847177 reports human HMGCLL1
(S)-HMG-CoA Km 75 micromolar at pH 8 versus 40 at pH 9.
PMID 22865860 also reports metal-dependent variation. Select only
the cytosol-facing ER-associated cohort with permissive metal.
Do not access l06_auh's mitochondrial substrate or ketone pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor
from runs.contributions.l07_aacs import acetoacetate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicLyase(Component):
    source = (
        "Use the pH 8 point as a proxy, not a cytosolic pH assumption. "
        "Taking 100 micromolar per U gives 0.75 U. Without a protein "
        "mass calibration use one cleavage per T at saturation, matching "
        "AACS unit-input turnover. Each six-carbon pulse splits 2 + 4."
    )
    active: Stock = reads_amount(U)
    hmg: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    half = parameter(0.75 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=turnover * active * hmg / (half + hmg),
        per_cycle=[spend(1, hmg), form(1, acetyl), form(1, ketone)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_associated_hmgcll1", U)
hmg = cell.stock(cytosol, "s_hmg_coa", U)
route = CytosolicLyase(active=active, hmg=hmg, acetyl=donor, ketone=acetoacetate)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume unit accessible enzyme replacement."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow relative to cleavage."),
)
# Compare a unit HMG-CoA pulse with zero substrate. CoA stays with
# the acetyl product. AACS must find another free CoA for ligation.
start: dict[Stock, Quantity] = {active: 1 * U, hmg: 0 * U}
