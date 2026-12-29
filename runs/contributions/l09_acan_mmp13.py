"""R-HSA-3791295. Fosang et al., PMID 8603731 demonstrate
interglobular aggrecan cleavage by MMP13. Track one canonical
MMP cut distinct from the ADAMTS5 branch, with G1 retained.
Compare type II collagen commitment as available aggregate varies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_acan import retained
from runs.contributions.l02_mmp13 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AggrecanCollagenase(Component):
    source = (
        "Borrow type II capture 1/(U T) and 5 T residence solely for "
        "equal-opportunity comparison. One committed MMP13 per aggregate "
        "returns upon cleavage. Water and catalytic metal buffered. "
        "Count ten HA repeats and one HAPLN1 in both bound and residual."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[spend(1, enzyme), spend(1, substrate), form(1, bound)])
    cleave = cycle(rate=finish * bound,
                   per_cycle=[spend(1, bound), form(1, enzyme), form(1, residual), form(1, released)],
                   publish_extent=True)


held = cell.stock(cytosol, "mmp13_held_acan_ha_hapln1", U)
residual = cell.stock(cytosol, "mmp13_acan_g1_ha_hapln1", U)
released = cell.stock(cytosol, "mmp13_acan_igd_c_terminal_fragment", U)
parts: tuple[Component, ...] = (
    AggrecanCollagenase(enzyme=active, substrate=retained, bound=held,
                        residual=residual, released=released),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, residual, released)}
