"""Activate a matrix octanoate pulse for the existing ETF branch.

P0C7M7 GO:0031956 ISS 151167, RHEA:48340. Reviewed human UniProt
P0C7M7 assigns mitochondrial localization and C6-C12 preference by
similarity. Use C8 as a hypothetical compatible donor. No specific
activity inferred for human ACSM4. Count AMP and diphosphate rather than
ADP. Matrix adenylate accounting includes l03_rars2.amp. The acyl-CoA
joins l10_etf, separate from cytosolic MBOAT4 and acyl carrier protein.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_etf import octanoyl
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OctanoateActivation(Component):
    source = (
        "Assume substrates below saturation and net forward transfer. "
        "Collapse adenylation and thioester formation into one event. "
        "At 3 U ATP and unit enzyme and CoA, assume 2 T mean activation."
    )
    active: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter((1 / 6) / (U * U * U * T), nonnegative=True)
    ligate = cycle(
        rate=activity * active * acid * acceptor * atp,
        per_cycle=[spend(1, acid), spend(1, acceptor), spend(1, atp),
                   form(1, product), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_acsm4", U)
octanoate = cell.stock(matrix, "octanoate", U)
reaction = OctanoateActivation(active=active, acid=octanoate, acceptor=coa, atp=atp_m,
                                product=octanoyl, amp=amp, ppi=ppi)
# Newly supplied ACSM4 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_acsm4
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as acsm4_location
from runs.nuclear_inventory import cell as acsm4_inventory
from runs.contributions.l09_turnover import Access as acsm4_access
acsm4_unloaded = acsm4_inventory.stock(acsm4_location, "acsm4_unloaded", U)
acsm4_retirement = 0.1 / T

# No extra octanoate before a defined pulse.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(acsm4_unloaded, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(acsm4_unloaded, acsm4_retirement, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, octanoate: 0 * U}


# ACSM4 (UniProt P0C7M7, RHEA:48340) supplies the matrix pool read by OctanoateActivation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACSM4", acsm4_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[acsm4_unloaded] = 0 * U
parts = (*parts,
    acsm4_access(pool=acsm4_unloaded).named("bl_acsm4_unloaded_access"),
    acsm4_access(pool=active).named("bl_acsm4_competent_access"),
)
