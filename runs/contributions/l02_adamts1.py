"""Q9UHI8. Can versican divert two aggrecan-processing proteases?

PMID 10930576 supports a distal ADAMTS1 cut in the CS-bearing
region, leaving HA attachment intact. Keep fragments distinct from
ADAMTS9 without mapping site numbers across species and isoforms.
PMIDs 36813235 and 40449594 support human V1 processing and a
sixfold higher versicanase activity of truncated ADAMTS9 than
ADAMTS1 at the canonical site. Transfer only that ratio to V1
capture. Keep the fragment pair and omit further cuts.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_acan import retained
from runs.contributions.l02_adamts9 import active as nine, DistalAggrecanCut
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VersicanV1Cut(AggrecanCollagenase):
    source = (
        "Select secreted V1, not yet attached to HA. Assume unit "
        "productive encounter for ADAMTS9 and common 5 T service, "
        "with buffered catalytic metals and water."
    )


(active, held, proximal, distal, v1, first, second, amino, tail) = states = tuple(
    cell.stock(cytosol, "matrix_" + name, U) for name in (
        "active_adamts1", "adamts1_acan_ha_hapln1", "adamts1_proximal_acan_ha_hapln1",
        "adamts1_distal_acan_g3", "free_versican_v1", "adamts1_versican_v1",
        "adamts9_versican_v1", "versikine_v1", "versican_v1_distal",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("adamts1_access"),
    Access(pool=v1).named("versican_v1_access"),
    DistalAggrecanCut(enzyme=active, substrate=retained, bound=held,
                      residual=proximal, released=distal).named("adamts1_acan"),
    VersicanV1Cut(enzyme=active, substrate=v1, bound=first, residual=amino,
                  released=tail, capture=1 / (6 * U * T)).named("adamts1_v1"),
    VersicanV1Cut(enzyme=nine, substrate=v1, bound=second,
                  residual=amino, released=tail).named("adamts9_v1"),
    synthesis(active, 0 * U / T, source="Optional processed extracellular input."),
    degradation(active, 0.05 / T, source="Match free ADAMTS9 20 T lifetime."),
)
# Vary V1 and compare biglycan cleavage and fibulin-2 bridging.
# Each cut yields one versikine and one tail. Both ACAN-bound and
# proximal states retain one HAPLN1 with ten HA repeats.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
