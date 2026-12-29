"""Q9P2N4. Does biglycan availability delay loss of aggrecan G3?

UniProt Q9P2N4 and PMID 12514189 motivate distal aggrecan
processing. Track a representative first cut leaving G1 and the
proximal core attached to HA but releasing the G3-bearing region.
PMID 40449594 finds biglycan cuts with a truncated construct.
Extend that choice conditionally to active extracellular enzyme.
Do not transfer its measured versicanase ratio to either substrate.
No assignment of propeptide status or residual fragment activity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_acan import retained
from runs.contributions.l02_bgn import bgn
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DistalAggrecanCut(AggrecanCollagenase):
    source = "Use MMP13 unit capture and 5 T cut, retaining ten HA repeats and one link protein."


class BiglycanProcessing(CollagenaseThree):
    source = "Match aggrecan kinetics and group biglycan fragments per core. Buffer water and zinc."


active, held, proximal, distal, occupied, fragments = states = tuple(
    cell.stock(cytosol, "matrix_adamts9_" + name, U) for name in (
        "active", "acan_ha_hapln1", "proximal_acan_ha_hapln1", "distal_acan_g3",
        "bgn", "bgn_fragment_sets",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("adamts9_access"),
    DistalAggrecanCut(enzyme=active, substrate=retained, bound=held, residual=proximal, released=distal),
    BiglycanProcessing(free=active, substrate=bgn, held=occupied, product=fragments),
    synthesis(active, 0 * U / T, source="Optional secreted active enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow 20 T free lifetime of extracellular MMP13."),
)
# Vary unbound biglycan and compare tenascin bridging and collagen VI
# occupancy. Add both held states to enzyme totals. Distal release
# matches proximal production, together accounting for one ACAN.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
