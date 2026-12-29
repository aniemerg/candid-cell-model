"""P83110. Can biglycan occupancy delay decorin processing?

PMID 15206957 mouse HtrA3 supports the substrate choice. Apply
conditionally to exposed human proteoglycans. Count active secreted
protease sites without fixing oligomer size, one site per engaged
core. Only unbound substrate enters. Keep glycan-bearing fragments
in sets without assigning specific cuts or growth factor affinity.
Do not claim a fixed direction for TGF-beta signaling.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import bgn
from runs.contributions.l02_dcn import dcn
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HTRA3Cleavage(CollagenaseThree):
    source = (
        "Assume unit encounter and 5 T service for either core "
        "as in the existing extracellular protease comparison. "
        "Buffer water and allow immediate free site reuse."
    )


active, biglycan, decorin, bgn_sets, dcn_sets = states = tuple(
    cell.stock(cytosol, "extracellular_htra3_" + name, U)
    for name in ("active_sites", "bgn", "dcn", "bgn_fragment_sets", "dcn_fragment_sets")
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("htra3_access"),
    HTRA3Cleavage(free=active, substrate=bgn, held=biglycan, product=bgn_sets).named("htra3_bgn"),
    HTRA3Cleavage(free=active, substrate=dcn, held=decorin, product=dcn_sets).named("htra3_dcn"),
    synthesis(active, 0 * U / T, source="Optional processed extracellular pulse."),
    degradation(active, 0.05 / T, source="Assume 20 T free lifetime as for MMP13."),
)
# Compare type VI contacts and soluble growth factor retention
# across HTRA3 inputs. Both engaged states hold one enzyme site.
# Add held and fragmented sets to each corresponding core total.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
