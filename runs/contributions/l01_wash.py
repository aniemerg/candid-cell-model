"""Illustrative WASH exposure and recruitment. All rates and starts are synthetic."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import destinations, l01_arp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WashExposure(Component):
    source = (
        "R03 CPX-1168 Complex properties (ComplexTab 360, inferred ECO:0005547): "
        "signal-dependent release of the inhibited WASH2P VCA domain. Assume "
        "a sustained signal and spontaneous reclosure. Count a preassembled "
        "cohort, leaving the (0) subunit multiplicities unresolved."
    )
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    signal = parameter(0.4 / T, nonnegative=True)
    recovery = parameter(0.2 / T, nonnegative=True)
    expose = flow(source=closed, target=exposed, rate=signal * closed)
    reclose = flow(source=exposed, target=closed, rate=recovery * exposed, publish_total=True)


class WashRecruitment(Component):
    source = (
        "R03 CPX-1168 Description links WASH to Arp2/3-dependent endosomal actin "
        "patches. CPX-2592 Description suggests cooperative filament and VCA "
        "binding. Hypothesize this variant is accessible to exposed WASH and "
        "that stimulation adds a recruitment route to the same bound state. "
        "Pool the cytosolic face of endosomes with cytosol, assume retromer "
        "localization and immediate WASH reuse. Filament acts as a scaffold."
    )
    exposed: Stock = reads_amount(U)
    filament: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    recruit = flow(
        source=free, target=bound, rate=capture * exposed * filament * free,
        publish_total=True,
    )


closed = cell.stock(cytosol, "wash_1168_closed", U)
exposed = cell.stock(cytosol, "wash_1168_exposed", U)
activation = WashExposure(closed=closed, exposed=exposed)
recruitment = WashRecruitment(
    exposed=exposed, filament=destinations.filament, free=l01_arp.free, bound=l01_arp.bound,
)

parts: tuple[Component, ...] = (activation, recruitment)
# Initially all modeled WASH is inhibited.
start: dict[Stock, Quantity] = {closed: 0.5 * U, exposed: 0 * U}
