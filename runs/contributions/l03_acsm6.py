"""Q6P461 RHEA:48340. Select straight-chain butyrate specifically
from R-HSA-8875013. This short-chain substrate assignment is inferred
from ACSM3, not established by the generic medium-chain annotation.
Assume an accessible matrix cohort and permissive Mg.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l03_acsm3 as reference
from runs.contributions.l03_acads import butyryl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StraightChainActivation(reference.BranchedActivation):
    source = (
        "Borrow ACSM3 two-stage ATP-dependent ligation kinetics. "
        "Represent butyryl-AMP bound until transfer to free CoA. "
        "Use one T per step at unit butyrate, CoA and 3 U ATP."
    )


active = cell.stock(matrix, "active_acsm6", U)
acid = cell.stock(matrix, "butyrate", U)
held = cell.stock(matrix, "acsm6_butyryl_amp", U)
# Newly supplied ACSM6 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_acsm6
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as acsm6_location
from runs.nuclear_inventory import cell as acsm6_inventory
from runs.contributions.l09_turnover import Access as acsm6_access
acsm6_unloaded = acsm6_inventory.stock(acsm6_location, "acsm6_unloaded", U)
acsm6_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    StraightChainActivation(active=active, acid=acid, intermediate=held, product=butyryl,
                            free=reference.coa, atp=reference.atp_m, amp=reference.amp, ppi=reference.ppi),
    Access(pool=active).named("acsm6_access"),
    synthesis(acsm6_unloaded, 0 * U / T, source="Optional assembled ACSM6 pulse."),
    degradation(acsm6_unloaded, acsm6_retirement, source="Assume 20 T free lifetime, protected intermediate."),
)
# At fixed C4 compare ACADS transfer to ETF. Any PPi extent in
# excess of AMP extent corresponds to C4 on occupied enzyme.
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U, held: 0 * U}


# ACSM6 (UniProt Q6P461, RHEA:48340) supplies the matrix pool read by
# StraightChainActivation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ACSM6", acsm6_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[acsm6_unloaded] = 0 * U
parts = (*parts,
    acsm6_access(pool=acsm6_unloaded).named("bl_acsm6_unloaded_access"),
)
