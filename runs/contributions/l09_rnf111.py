"""RNF111 removes SKI from a promoter-bound SMAD2/4 cohort.

Q6ZNA4. PMID 17510063 and PMID 21998011 support Arkadia-mediated
SKI turnover and repression by promoter-associated corepressors.
Assume one mobile SKI can silence one reporter-bound SMAD2/4 pair
until escape or ubiquitination. The repressed state retains the
promoter, the two phosphates on SMAD2 and both Smads. Compare
l07_rbpms.message and l07_smad.bound in simultaneous SMAD pulses
at fixed SKI supply. All SKI degradation uses l09_ark2c stocks.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_ark2c as bmp
from runs.contributions.l07_rbpms import occupied
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ReporterSilencing(bmp.SkiRepression):
    source = (
        "Use the promoter-bound pair in the trimer position. Borrow "
        "SKI occupancy and commitment scales from ARK2C. PMID 26656854 "
        "supports secondary ubiquitin docking for both ligases. Assume "
        "tagging releases the occupied promoter for immediate reuse."
    )


active = cell.stock(nucleus, "active_rnf111", U)
repressed = cell.stock(nucleus, "smad_reporter_ski", U)
silencing = ReporterSilencing(trimer=occupied, ski=bmp.ski, repressed=repressed,
                              ligase=active, donor=nuclear_donor, ub=ubiquitin, tagged=bmp.tagged)
parts: tuple[Component, ...] = (
    silencing, Access(pool=occupied).named("smad_reporter_access"),
    Access(pool=bmp.ski).named("shared_ski_access"),
    Access(pool=repressed).named("ski_reporter_access"),
    synthesis(active, 0.05 * U / T, source="Assume matching ARK2C and RNF111 supply."),
    degradation(active, 0.1 / T, source="Borrow ARK2C lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, repressed: 0 * U}
