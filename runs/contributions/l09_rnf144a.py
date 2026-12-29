"""R-HSA-8938770, PMIDs 26216882 and 24979766. Follow a finite
cytosolic PRKDC pool at the endosomal membrane. Engaged UBE2L3
cannot also charge ARIH1 or Parkin. Retain one ubiquitin through
the RBR intermediate. A single transfer does not commit to disposal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2l3 import charged, idle
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalRbr(Component):
    source = (
        "Assume substrate-first recruitment with committed donor "
        "capture. Borrow ARIH1 1/(U T) encounter and 0.5 T thiol "
        "exchange and transfer times. One active ligase equivalent "
        "includes membrane association and competent oligomer state."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    relay = parameter(2 / T, nonnegative=True)
    capture = cycle(rate=bind * enzyme * client, per_cycle=[move(1, enzyme, pair), spend(1, client)])
    escape = cycle(rate=off * pair, per_cycle=[move(1, pair, enzyme), form(1, client)])
    engage = cycle(rate=bind * pair * charged, per_cycle=[move(1, pair, ternary), spend(1, charged)])
    load = cycle(rate=relay * ternary, per_cycle=[move(1, ternary, intermediate), form(1, idle)])
    transfer = cycle(rate=relay * intermediate,
                     per_cycle=[move(1, intermediate, enzyme), form(1, tagged)], publish_extent=True)


active, client, pair, ternary, intermediate, tagged = (
    cell.stock(cytosol, name, U) for name in (
        "endosomal_rnf144a", "soluble_prkdc", "rnf144a_prkdc", "rnf144a_prkdc_ube2l3_ub",
        "rnf144a_ub_prkdc", "monoub_prkdc",
    )
)
parts: tuple[Component, ...] = (
    EndosomalRbr(enzyme=active, client=client, pair=pair, charged=charged, ternary=ternary,
                 intermediate=intermediate, idle=idle, tagged=tagged),
    Access(pool=pair).named("rnf144a_prkdc_access"),
    Access(pool=active).named("rnf144a_access"),
    synthesis(active, 0 * U / T, source="Optional endosomal cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T ARIH1 idle lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, client, pair, ternary, intermediate, tagged)}
