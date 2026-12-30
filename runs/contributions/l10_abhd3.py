"""Restrict the ER donor pulse to sn-1 C14 sn-2 C18:2 PC in this comparison.

Q8WU67 GO:0008970 IMP 573147. PMCID PMC3201731 Fig 1d, C8161 cell
lysates on C14/18:2-PC showed stronger enrichment of PLA1 than PLA2
activity. Select the sn-1 branch only. Fold ER accessibility into active
enzyme and assume a homogeneous supplied PC cohort for this pulse.
Set eligibility to zero for unrelated PC. Water and protons implicit.
Observe PITPNA export, LRAT competition and l01_lpc isomerization.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l11_rbp1 import lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MyristoylCleavage(Component):
    source = (
        "Use the shared ER PC allocation. Assume a 2 T mean wait for "
        "cleavage at unit active enzyme. No activity ratio inferred."
    )
    active: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    eligibility = parameter(1, within=(0, 1))
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * eligibility * active * pc,
        per_cycle=[spend(1, pc), form(1, lyso), form(1, acid)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "accessible_abhd3", U)
myristate = cell.stock(cytosol, "free_myristate", U)
reaction = MyristoylCleavage(active=active, pc=er_pc, lyso=lpc, acid=myristate)
# No released myristate before the PC pulse.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, myristate: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=myristate).named("bl_l10_abhd3_myristate_access"),
)
