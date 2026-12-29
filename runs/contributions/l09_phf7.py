"""Q9BWX1. PMID 32726616 supports H3K14 ubiquitination in
postmeiotic mouse spermatids. Restrict this human extrapolation to
a supplied active nuclear PHF7 pulse. Assume access to the same
free lysines as PCAF. Stop at one ubiquitin without introducing
histone eviction or a change in the chromatin opening law.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_pcaf989 import h3
from runs.contributions.l09_ube2d1 import H3Transfer, site, charged
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class K14Transfer(H3Transfer):
    source = (
        "Use nuclear UBE2D1 as a replaceable E2, borrowing the "
        "1/(U² T) UHRF1 mark transfer and returning its free site. "
        "Assume acetylation and ubiquitination exclude one another."
    )


active = cell.stock(nucleus, "active_phf7", U)
marked = cell.stock(nucleus, "h3k14_monoubiquitinated", U)
route = K14Transfer(ligase=active, charged=charged, site=site, tail=h3, marked=marked).named("phf7_k14transfer")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Tissue-restricted pulse only."),
    degradation(active, 0.1 / T, source="Borrow PCAF 10 T lifetime."),
)
# Compare PCAF output and UHRF1 marking. Each new site counts once
# toward H3K14 and holds one donor from the UBE2D1 budget.
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
