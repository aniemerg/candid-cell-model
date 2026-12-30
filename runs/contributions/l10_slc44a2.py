"""SLC44A2 choline entry supplies cytosolic CHKB and competing sinks.

Q8IWA5 GO:0015220. PMID 20665236 found detectable choline uptake for
human CTL2-P2 but not P1 in Xenopus oocytes. Count only surface P2.
Use the CHT1 outside pulse and assume a sustained inward driving force
over that short window. Any ion dependence is folded into turnover.
An extra unit imported removes one unit outside, irrespective of which
carrier wins access. No implication of tissue coexpression.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l06_chkb import choline
from runs.contributions.l08_cht1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CholineEntryP2(Component):
    source = (
        "Borrow the illustrative CHT1 scales of 1 U half occupancy and "
        "1/T turnover. Assume access to at most one outside pool per T. "
        "No conversion of oocyte tracer uptake to human flux."
    )
    surface: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    clearance = parameter(1 / T, nonnegative=True)
    access = share(external, capacity=clearance * external, grant=proportional)
    uptake = cycle(
        rate=turnover * surface * external / (1 * U + external),
        per_cycle=[move(1, external, internal)],
        publish_extent=True,
    )


p2 = cell.stock(cytosol, "surface_slc44a2_p2", U)
entry = CholineEntryP2(surface=p2, external=outside, internal=choline)
parts: tuple[Component, ...] = (
    entry,
    synthesis(p2, 0.1 * U / T, source="Assume replacement at 1 U surface P2."),
    degradation(p2, 0.1 / T, source="Borrow CHT1 illustrative 10 T mean lifetime."),
)
# External choline remains zero until supplied by a scenario.
start: dict[Stock, Quantity] = {p2: 1 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=p2).named("bl_l10_slc44a2_p2_access"),
)
