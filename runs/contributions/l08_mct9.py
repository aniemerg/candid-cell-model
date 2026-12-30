"""Q7RTY1 RHEA:73043. PMID 31784090 explicitly describes creatine
uptake through human MCT9 in Xenopus oocytes despite the packet's
creatinine label. Use the abstract's two apparent creatine Km values
23.7 and 237 mM. Borrow 1 mM/U on both sides from MCT12.

Assume fixed permissive extracellular pH. Na-free uptake was about
half the Na-present value. Treat sodium as a modifier, without an
obligate transported Na or H. Compare CKB charging with the same
external creatine and varying sodium. Include the competing CRT draw.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_creatine import outside, creatine
from runs.contributions.l10_nak import sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumSensitiveExchange(Component):
    source = (
        "Assume two equal fractions of one 1/T transport capacity, "
        "symmetric reverse kinetics and a 1 U Na response midpoint. "
        "Do not assign the two kinetic components to separate proteins."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    fraction = parameter(0.5, within=(0, 1))
    high = parameter(23.7 * U, within=(0.001, 1000))
    low = parameter(237 * U, within=(0.001, 1000))
    _total_creatine = external + internal
    _weight = fraction / (high + _total_creatine) + (1 - fraction) / (low + _total_creatine)
    _modifier = 0.5 + 0.5 * sodium / (sodium + 1 * U)
    _rate = turnover * carrier * _weight * _modifier
    uptake = flow(source=external, target=internal, rate=_rate * external, publish_total=True)
    release = flow(source=internal, target=external, rate=_rate * internal, publish_total=True)


carrier = cell.stock(cytosol, "surface_mct9", U)
route = SodiumSensitiveExchange(carrier=carrier, external=outside, internal=creatine, sodium=sodium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional surface pulse only."),
    degradation(carrier, 0.1 / T, source="Borrow CRT 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_mct9_carrier_access"),
)
