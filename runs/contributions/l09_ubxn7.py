"""O94888. PMID 22537386 supports UBXN7 docking to neddylated
CUL2 and altered HIF1A turnover in human cells. Select reversible
occupancy of the nuclear CUL2–RBX1 pool released by l09_nedd8.
Assume temporary exclusion from other assemblies and protection
from loss. Test availability for KLHDC2 and VHL without assigning
either client to UBXN7 directly. Stop before p97 recruitment.
PMID 35579278 total 176000 copies does not assign nuclear amount.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vhl import core
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NeddylatedCoreDocking(InhibitorBinding):
    source = (
        "One UIM-mediated contact per available core. Borrow "
        "1/(U T) capture and 0.5/T release for a short docking "
        "window. Retain NEDD8 on CUL2 upon dissociation. No "
        "binding to the unneddylated precursor."
    )


free = cell.stock(nucleus, "free_ubxn7", U)
held = cell.stock(nucleus, "ubxn7_nedd8_cul2_rbx1", U)
parts: tuple[Component, ...] = (
    NeddylatedCoreDocking(inhibitor=free, partner=core, bound=held),
    Access(pool=free).named("free_ubxn7_access"),
    # The docked core is released here and also recruits the p97 motor
    # (l06_ubxn7_vcp), so it needs a policy of its own.
    Access(pool=held).named("ubxn7_nedd8_cul2_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear adaptor pulse."),
    degradation(free, 0.1 / T, source="Borrow DCNL1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


# UBXN7 (UniProt O94888, GO:0031625) supplies the nucleus pool read by
# NeddylatedCoreDocking.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UBXN7", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
