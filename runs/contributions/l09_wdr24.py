"""Q96S15, PMID 36528027, cytosolic lysosome face. Use assembled
CASTOR-free GATOR2 cages containing WDR24. Follow one interaction
per cage despite two WDR24 copies. Assume exchange with the pooled
UBE2D sites can supply UBE2D3 activity. Model one precharged donor
package as an effective K6-linked chain, not a degradation signal.

Existing Rag hydrolysis already has a lumped leucine response. Set
extra tagging to zero by default and compare positive coupling as
a sensitivity case for persistent inhibition after a leucine pulse.
No inference of an independent additive effect size.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1
from runs.contributions.l08_castor1 import free
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GatorEditing(Component):
    source = (
        "Assume complete GAP inhibition in the tagged fraction only. "
        "Use l06_gator Sestrin2 0.2 U half response. Borrow PEX5L unit "
        "E2 encounter and assume 1 T transfer at unit GATOR2 and GATOR1. "
        "No editing of the K6-linked chain during this pulse."
    )
    cage: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    coupling = parameter(0 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(
        rate=coupling * cage * site * package * signal / (0.2 * U + signal),
        per_cycle=[move(1, cage, occupied), spend(1, site), spend(1, package)],
    )
    tag = cycle(
        rate=transfer * occupied * gap,
        per_cycle=[move(1, gap, inhibited), move(1, occupied, cage), form(1, site)],
        publish_extent=True,
    )


bound = cell.stock(cytosol, "gator2_ub_ube2d3", U)
marked = cell.stock(cytosol, "gator1_k6ub_nprl2", U)
route = GatorEditing(cage=free, signal=leucine, gap=gator1, site=e2, package=donor,
                     occupied=bound, inhibited=marked)
parts: tuple[Component, ...] = (
    route, Access(pool=free).named("wdr24_cage_access"), Access(pool=gator1).named("gator1_access"),
    degradation(marked, 0.05 / T, source="Match unmarked GATOR1 turnover per PMID 36528027."),
)
# Compare coupling 1/(U² T) against zero. Count bound in both GATOR2 and
# E2 totals and marked in GATOR1. Assembly remains in l08_seh1l and l06_gator.
start: dict[Stock, Quantity] = {bound: 0 * U, marked: 0 * U}
