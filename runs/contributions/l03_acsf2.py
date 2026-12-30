"""Q96CM8 RHEA:48340 PMID 17762044 Table 4. Human ACSF2
expression increased octanoate activation. Follow accessible matrix
C8 with ACSM4 as competitor. No transfer of whole-cell activity per
mg to mitochondrial turnover per enzyme site.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l03_acsm3 as reference
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acsm4 import octanoate
from runs.contributions.l10_etf import octanoyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OctanoylAdenylation(reference.BranchedActivation):
    source = (
        "Borrow ACSM3 two-stage law with 1 T per stage at 3 U ATP "
        "and unit octanoate and CoA. Assume protected bound enzyme "
        "and buffered Mg. Only the transfer step delivers MCAD substrate."
    )


active = cell.stock(matrix, "active_acsf2", U)
held = cell.stock(matrix, "acsf2_octanoyl_amp", U)
route = OctanoylAdenylation(active=active, acid=octanoate, intermediate=held,
                           free=reference.coa, product=octanoyl, atp=reference.atp_m,
                           amp=reference.amp, ppi=reference.ppi)
# Mathieson PMID 29449567 Data 2 row 71, nondividing human
# hepatocytes 68.967 and 73.828 h. Borrow the mean for free
# sites with the ACSM3 local mapping of 10 min/T.
loss = 0.693147 / (71.3975 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("acsf2_free_access"),
    Access(pool=octanoate).named("matrix_octanoate_access"),
    synthesis(active, loss * (1 * U), source="Assume unit free site maintenance."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Vary CoA at fixed C8. Bound acyl-AMP counts toward both substrate
# and adenylate inventory until AMP and octanoyl-CoA are released.
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U}


# ACSF2 (UniProt Q96CM8, RHEA:48340) supplies the matrix pool read by OctanoylAdenylation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACSF2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
