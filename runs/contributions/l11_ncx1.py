"""Reversible surface exchange with a fixed inward electrical bias.

Supply surface NCX1 in the cardiac calcium pulse. Compare forward minus
reverse extent with the change in Na/K pump work and mitochondrial uptake.
For each net forward cycle one Ca leaves and three Na enter. The charge
difference is carried by an implicit voltage clamp. No ATP charged here.
The reference omits this additional transporter cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SodiumCalciumExchange(Component):
    source = (
        "R03 P32418 rows 240749 and 240807 (IDA). Human NCX1 structure "
        "doi:10.1038/s41467-023-41885-4. Giant cardiac patch flux ratio "
        "about 3.2 in both directions (doi:10.1038/nature02271). Keep "
        "only canonical 3:1 cycles. Assume equal effective volumes and "
        "low-occupancy mass action. Set forward flux at 3 U Na outside, "
        "1 U Ca inside and 1 U NCX to 0.1 U/T, matching reference Na/K "
        "pump cycles. Synthetic tenfold bias favors net positive charge "
        "entry at matched amounts. Other ion allocation can shift reversal."
    )
    active: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    activity = parameter((0.1 / 27) / (U * U * U * U * T), nonnegative=True)
    reverse_weight = parameter(0.1, nonnegative=True)
    export = cycle(
        rate=activity * active * ca_in * na_out * na_out * na_out,
        per_cycle=[move(1, ca_in, ca_out), move(3, na_out, na_in)],
        publish_extent=True,
    )
    reentry = cycle(
        rate=reverse_weight * activity * active * ca_out * na_in * na_in * na_in,
        per_cycle=[move(1, ca_out, ca_in), move(3, na_in, na_out)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_ncx1", U)
exchange = SodiumCalciumExchange(
    active=active, na_in=sodium_in, na_out=sodium_out, ca_in=calcium, ca_out=bath,
)
supply = synthesis(active, 0 * U / T, source="Pulse of active exchanger without replenishment.")
loss = degradation(active, 0.1 / T, source="Borrow l10_nak 10 T membrane lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
