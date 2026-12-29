"""O43497 RHEA:29671. Optional low-voltage surface Cav3.1 pulse.
PMID 10648811 supports human channel activity. The fast inactivation
of Cav3.1 versus Cav3.3 is summarized in doi:10.1152/physrev.00018.2002.
Resolve one episode on an imposed inward drive. No repeated firing,
repolarization, direct RyR coupling, synthesis or removal in this window.

Compare SERCA capture and PMCA export at equal initial store and bath
with varying ready channels. Count one pore-forming chain per ready,
open or inactive channel. Each entry relocates one bath calcium.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cav31(Component):
    source = (
        "Assume a fixed low-threshold depolarizing pulse after recovery. "
        "Choose opening at 4/T and transient inactivation at 2/T as "
        "for Kv1.4. Borrow the Cav1.2 calcium transfer scale, ignoring "
        "single-channel conductance differences. No ms to T mapping."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    opening = parameter(4 / T, nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    activate = flow(source=ready, target=opened, rate=opening * ready)
    inactivate = flow(source=opened, target=inactive, rate=closure * opened)
    entry = flow(source=outside, target=inside, rate=permeability * opened * outside,
                 publish_total=True)


ready, opened, inactive = (
    cell.stock(cytosol, "surface_cav31_" + state, U) for state in ("ready", "open", "inactive")
)
route = Cav31(ready=ready, opened=opened, inactive=inactive, outside=bath, inside=calcium)
# Owner policy: l08_cachd1 also takes ready channels. The 5/T ceiling
# leaves the 4/T opening unthrottled beside unit capture, as in l02_cav3.
parts: tuple[Component, ...] = (route, Access(pool=ready, ceiling=5 / T).named("cav31_ready_access"))
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, inactive: 0 * U}
