"""MAR02487 RHEA:30140. Select saturated C18 ester and mitochondrial
ACOT2 P49753. PMIDs 10944470 and 16940157 support long-chain activity.
P49753 lists 488 nmol/min/mg for C18-acyl-CoA. No mapping from assay
protein mass to active sites in U. No exit of free stearate assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_stearoyl import c18
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(matrix, "active_acot2", U)
acid = cell.stock(matrix, "stearate", U)
parts: tuple[Component, ...] = (
    Access(pool=c18).named("matrix_stearoyl_coa_access"),
    synthesis(active, 0 * U / T, source="Follow optional imported ACOT2 sites."),
    degradation(active, 0.05 / T, source="Borrow ACOT7 20 T lifetime."),
)
# Vary ACOT2 at matched C18. Each C18 diverted from VLCAD leaves
# its entire chain in acid and returns one CoA for DLAT transfer.
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U}


# ACOT2 (UniProt P49753, RHEA:16645) supplies the matrix pool read by LongChainCompetition.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ACOT2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
