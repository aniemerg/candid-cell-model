"""P57103 RHEA:69955. Select glial NCX3-BC, not AC.
Tal et al. (2016) summarized in PMC6813793 support CBD2 calcium
binding specific to B-containing variants and possible relief of
Na-induced inactivation. Assume regulatory ion occupancy is negligible
relative to bulk pools. Sodium inactivation is a kinetic transition,
not a second sodium transport path.

Compare Ca left for SERCA and Na/K pump use after the same GAT3
pulse with initially inactive versus recovered NCX3. Track active
and inactive units plus retirement. Every net calcium exported adds
three cytosolic Na from the bath. Preserve both ion totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ncx1 import SodiumCalciumExchange, calcium, bath, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ncx3Recovery(Component):
    source = (
        "Assume one T switching time per direction at half response. "
        "Take 3 U reference Na from NCX1. Use 0.5 U calcium at assumed "
        "1 µM/U as a high-affinity proxy from the family sensor range "
        "in PMC6813793, not a measured CBD2 activation constant. "
        "Share at 2/T with retirement. Use NCX1 transport bias."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    na: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    rate = parameter(2 / T, nonnegative=True)
    sodium = parameter(3 * U, within=(0.001, 1000))
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    pause = flow(source=active, target=inactive, rate=rate * active * na / (sodium + na))
    recover = flow(source=inactive, target=active, rate=rate * inactive * ca / (midpoint + ca))


active = cell.stock(cytosol, "surface_ncx3_bc_active", U)
inactive = cell.stock(cytosol, "surface_ncx3_bc_inactive", U)
exchange = SodiumCalciumExchange(active=active, na_in=sodium_in, na_out=sodium_out,
                                 ca_in=calcium, ca_out=bath).named("ncx3_bc_exchange")
parts: tuple[Component, ...] = (
    exchange, Ncx3Recovery(active=active, inactive=inactive, na=sodium_in, ca=calcium),
    Access(pool=active).named("ncx3_active_access"), Access(pool=inactive).named("ncx3_inactive_access"),
    synthesis(active, 0 * U / T, source="Optional pulse of mature glial surface protein."),
    *(degradation(s, 0.1 / T, source="Borrow NCX1 10 T residence.") for s in (active, inactive)),
)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U}
