"""P39060 PMID 15950618 human collagen XVIII C-terminal domain
digestions. Select accessible NC1 hinge sites before any second
trimming. Keep the longer endostatin-containing products distinct
by protease. Do not equate them to isolated 20 kDa endostatin.
Use chain equivalents, at most three sites per homotrimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col5_turnover import active as nine
from runs.contributions.l02_mmp13 import active as thirteen
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NcOneRelease(AggrecanCollagenase):
    source = (
        "Borrow aggrecan 1/(U T) encounter and 5 T committed dwell. "
        "Assign equal access to isolate enzyme availability. "
        "One hydrolysis per site with water and metal buffered."
    )


hinge = cell.stock(cytosol, "matrix_col18a1_hinge", U)
parts: tuple[Component, ...] = (Access(pool=hinge).named("col18a1_access"),)
start: dict[Stock, Quantity] = {hinge: 0 * U}
for label, enzyme in (("mmp9", nine), ("mmp13", thirteen)):
    prefix = "col18a1_" + label
    held, core, fragment = states = tuple(
        cell.stock(cytosol, prefix + suffix, U) for suffix in ("_held", "_core", "_long_endostatin")
    )
    parts += (NcOneRelease(enzyme=enzyme, substrate=hinge, bound=held,
                           residual=core, released=fragment).named(prefix),)
    start.update({s: 0 * U for s in states})
# At matched active proteases, vary hinge supply and compare type V
# cleavage and type II/XI availability. Count one protease per held
# chain and one retained matrix remnant per released C terminus.
