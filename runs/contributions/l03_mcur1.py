"""Q96AQ8. Cell Reports S2211124716304776 reports MCU and EMRE
binding and a scaffolding role in mammalian cells. Test this role
in an optional human channel cohort only. Preserve the existing
unassisted assembly path. No direct Ca transport by MCUR1 or
change to membrane potential or mature channel gating.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_smdt1 import bare, free, awaiting_sensor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ScaffoldDelivery(Component):
    source = (
        "Select one MCUR1 site per EMRE. Reserve EMRE before "
        "docking to a three-EMRE tetramer and release scaffold "
        "at handoff. Borrow the unassisted unit encounter scale "
        "and allow 2 T residence if no pore arrives. Hold mature "
        "MCUR1 supply fixed over the short assembly pulse."
    )
    scaffold: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * scaffold * subunit,
                 per_cycle=[move(1, scaffold, held), spend(1, subunit)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, scaffold), form(1, subunit)])
    dock = cycle(rate=on * held * pore,
                 per_cycle=[move(1, held, scaffold), move(1, pore, ready)], publish_extent=True)


factor = cell.stock(matrix, "inner_membrane_mcur1", U)
held = cell.stock(matrix, "mcur1_emre", U)
parts: tuple[Component, ...] = (
    ScaffoldDelivery(scaffold=factor, subunit=free, held=held, pore=bare, ready=awaiting_sensor),
    Access(pool=held).named("mcur1_delivery_access"),
    Access(pool=bare).named("mcur1_mcu_access"),
)
# Compare EMRE loss to m-AAA and MICU recruitment as factor
# increases. Add held to the EMRE balance. Each completed pore
# consumes one more EMRE before sensor-dependent uptake can spend
# two electrical drive units per calcium ion.
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
