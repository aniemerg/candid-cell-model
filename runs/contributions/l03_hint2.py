"""Q9BX68 RHEA:67916 PMID 16762638. Assume matrix accessibility
of a finite AMP-NH2 pulse. Endogenous supply unknown. PMID 31990367
finds similar catalytic efficiencies for HINT1 and HINT2 with model
substrates but different turnover and Km. Borrow the HINT1 component
as a null comparison for this substrate. Its 1 U midpoint and one
turnover/T remain assumptions. Count active sites of assembled HINT2.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l03_rars2 import amp
from runs.contributions.l07_hint1 import Phosphoramidase
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(matrix, "active_hint2", U)
substrate = cell.stock(matrix, "adenosine_phosphoramidate", U)
# Mathieson PMID 29449567 Data 2 row 2003 primary nondividing
# hepatocytes, 315.742 and 312.719 h. Assume 10 min/T locally
# and apply the mean total protein lifetime proxy to active sites.
loss = 0.693147 / (314.2305 * 6 * T)
parts: tuple[Component, ...] = (
    Phosphoramidase(enzyme=active, substrate=substrate, nucleotide=amp,
                    nitrogen=ammonium).named("matrix_hint2"),
    synthesis(active, loss * (1 * U), source="Balance assumed unit active sites."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Increase HINT2 at fixed substrate and compare AK3 and CPS1
# substrate supply. One AMP and one ammonium per hydrolysis.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}


# HINT2 (UniProt Q9BX68, RHEA:67916) supplies the matrix pool read by Phosphoramidase.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HINT2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
