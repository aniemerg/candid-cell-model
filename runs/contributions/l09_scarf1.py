"""Q14162. PMID 9395444 human endothelial SREC recognizes Ac-LDL.
PMID 15145948 mouse macrophage joint SR-A and SREC-I contribution.
Borrow the pairing for a conditional human macrophage tracer pulse.
Keep extracellular tracers distinct until lysosomal ester delivery.
At fixed oxidized tracer compare SCARF1 adhesion and MSR1 matrix
occupancy. Include each bound unit in its site and tracer totals.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_msr1 import Scavenging, receptor as msr1, ester
from runs.contributions.l11_scarf1 import ScavengerAccess, receptor as scarf1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcetylatedCapture(Scavenging):
    source = (
        "Assume one tracked cholesteryl oleate per Ac-LDL as in the "
        "oxidized pulse. Borrow encounter 1/(U T), dissociation and "
        "delivery with receptor recycling 0.5/T from MSR1 for both. "
        "No measured affinity or relative abundance inferred."
    )


particle, first, second = (
    cell.stock(cytosol, name, U) for name in ("outside_acldl_tracer", "scarf1_acldl", "msr1_acldl")
)
parts: tuple[Component, ...] = (
    ScavengerAccess(particle=particle).named("acldl_access"),
    AcetylatedCapture(particle=particle, receptor=scarf1, bound=first, ester=ester).named("scarf1_acldl"),
    AcetylatedCapture(particle=particle, receptor=msr1, bound=second, ester=ester).named("msr1_acldl"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (particle, first, second)}
