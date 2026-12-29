"""Q96PM5, Reactome R-HSA-9954727 and R-HSA-9954737.

PMIDs 33909987, 37120596 and 37676773 support recognition of exposed
alanine tails. Start after extraction into the shared l09_klhdc10
cohort because release chemistry is unresolved. Resolve an initial
RCHY1 encounter followed by recruitment of Ub:UBE2D2, then two more
transfers after initiation. Use three conjugates for K48 tagging and
return UBE2D at each transfer. Assume pooled cytosolic UBE2D can
support the in vitro UBE2D2 activity. No assignment of other clients.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_rqc import extracted
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_klhdc10 import TailCapture, TailTagging, client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Match KLHDC10 encounter and release scales to isolate the effect of
# ligase availability. No additional requirement for the Elongin pair.
active = cell.stock(cytosol, "active_rchy1", U)
stages = tuple(cell.stock(cytosol, f"rchy1_tail_ub_{i}", U) for i in range(4))
bound = tuple(cell.stock(cytosol, f"rchy1_tail_ub_{i}_with_ube2d_ub", U) for i in range(3))
capture = TailCapture(client=client, ligase=active, bound=stages[0], finished=stages[3],
                      product=extracted).named("rchy1_tail_capture")
steps = tuple(
    TailTagging(occupied=stages[i], e2=e2, package=charged, complexed=bound[i],
                tagged=stages[i + 1]).named(f"rchy1_transfer_{i + 1}")
    for i in range(3)
)
parts: tuple[Component, ...] = (
    capture, *steps, Access(pool=active).named("rchy1_access"),
    Access(pool=client).named("alanine_tail_access"),
    synthesis(active, 0.025 * U / T, source="Match KLHDC10 precursor supply."),
    degradation(active, 0.1 / T, source="Assume matched free lifetime, clients protect ligase."),
)
# Each intermediate holds one tail and one RCHY1. Bound forms add a
# charged E2. Compare KLHDC10 turnover at matched tail and E2 input.
start: dict[Stock, Quantity] = {active: 0.25 * U, **{s: 0 * U for s in (*stages, *bound)}}
