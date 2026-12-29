"""Q9P0X4 RHEA:29671. PMID 10749850, human Cav3.3 versus
Cav3.1 currents in HEK293, up to sixfold slower activation and
inactivation. Select that limiting comparison, holding open-channel
permeability constant to isolate timing. No assumed conversion to ms.

Compare early and late PMCA demand with equal ready channel amounts
in separate depolarized windows above both thresholds. Follow one
pore chain through all three states with no turnover or reactivation
over this interval. Each inward Ca leaves the same finite bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions.l08_cav31 import Cav31, calcium, bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cav33(Cav31):
    source = "Use Cav3.1 hazards divided by six at fixed inward drive, before repolarization."
    opening = parameter((4 / 6) / T, nonnegative=True)
    closure = parameter((2 / 6) / T, nonnegative=True)
    activate = flow(source=Cav31.ready, target=Cav31.opened, rate=opening * Cav31.ready)
    inactivate = flow(source=Cav31.opened, target=Cav31.inactive, rate=closure * Cav31.opened)


ready, opened, inactive = (
    cell.stock(cytosol, "surface_cav33_" + state, U) for state in ("ready", "open", "inactive")
)
route = Cav33(ready=ready, opened=opened, inactive=inactive, outside=bath, inside=calcium)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}
