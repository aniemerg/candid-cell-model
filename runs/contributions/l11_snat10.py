"""Optional Golgi glutamine redistribution feeds the existing QARS1 reaction.

Chargeable cytosolic glutamine uses l01_aspg access. Each transport step
conserves lumen plus cytosol, while aminoacylation and other sinks draw on
cytosol alone. No direct regulation of the translation machinery is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_snat1 import glutamine
from runs.protein_turnover import degradation, synthesis


class GolgiGlutamine(Component):
    source = (
        "Q9HBR0 row 694857 IDA, PMC6940841 ER/Golgi localization. "
        "PMC5458457 Xenopus oocyte glutamine tracer experiments motivate "
        "bidirectional transfer. Native driving ions and sided kinetics "
        "unresolved. Assume a buffered ionic environment, equal partition "
        "at equal concentrations and one tenth effective lumen volume. "
        "At unit protein assume lumen emptying on the shared 1 T charging "
        "scale and proportionately slower refilling per cytosolic unit."
    )
    transporter: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    clearance = parameter(1 / (U * T), nonnegative=True)
    volume_ratio = 0.1
    export = flow(
        source=lumen, target=cyt, rate=clearance * transporter * lumen, publish_total=True,
    )
    refill = flow(
        source=cyt, target=lumen, rate=clearance * volume_ratio * transporter * cyt,
        publish_total=True,
    )


active = golgi_stock("active_slc38a10")
lumen = golgi_stock("glutamine")
exchange = GolgiGlutamine(transporter=active, lumen=lumen, cyt=glutamine)
supply = synthesis(active, 0 * U / T, source="Optional Golgi membrane cohort.")
loss = degradation(active, 0.1 / T, source="Borrow the 10 T SNAT1 lifetime assumption.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 0 * U}
