"""Q5M8T2 GO:0005460 and GO:0030672. Qian et al., eLife 65417,
doi:10.7554/eLife.65417 Figs 4–5: localization and organelle uptake
support a candidate vesicular UDP-glucose route. Follow intact donor
in a synaptic vesicle comparison. Do not infer neurotransmitter release,
vesicular glycosylation, or transport of other enriched metabolites.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l10_glycogen import udp_glucose
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VesicularSugar(Component):
    source = (
        "Assume sustained inward drive and negligible backflow during "
        "a short pulse. Counterion coupling unresolved. Choose the same "
        "0.5/T hazard at unit carrier as GYS1 at unit enzyme to expose "
        "competition for the shared cytosolic donor."
    )
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    load = flow(source=donor, target=stored, rate=uptake * carrier * donor, publish_total=True)


carrier = cell.stock(vesicle, "active_slc35d3", U)
stored = cell.stock(vesicle, "udp_glucose", U)
transport = VesicularSugar(carrier=carrier, donor=udp_glucose, stored=stored)
supply = synthesis(carrier, 0 * U / T, source="No insertion during this optional vesicle pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow VGLUT1 model 10 T residence.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Supply membrane carrier with the UDP-glucose pulse. No added vesicles by default.
start: dict[Stock, Quantity] = {carrier: 0 * U, stored: 0 * U}
