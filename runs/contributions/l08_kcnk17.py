"""Q96T54 RHEA:29463. Optional surface TALK-2 dimers.
PMIDs 11248242 and 11263999 support human alkaline activation.
Use the MCT1 exchangeable external proton stock as a monotone proxy
only. No pH calibration, proton movement through the channel or
intracellular acid sensing assumed.

At equal initial K gradient compare K availability to the Na/K pump
during MCT1 export versus uptake. One K transferred changes the
opposite pool equally. Count two chains per delivered or retired pore.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TalkTwo(Component):
    source = (
        "Assume 10% permissive fraction at the 1 U reference proton "
        "pool to represent weak basal activity. Use a single effective "
        "inhibitory site, equal volumes, zero voltage and TRAAK maximal "
        "permeability. Ignore rectification outside this clamp."
    )
    channel: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    half = parameter((1 / 9) * U, within=(0.001, 1000))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _rate = permeability * channel * half / (half + proton)
    entry = flow(source=external, target=internal, rate=_rate * downhill.of(external, internal),
                 publish_total=True)
    release = flow(source=internal, target=external, rate=_rate * downhill.of(internal, external),
                   publish_total=True)


surface = cell.stock(cytosol, "surface_kcnk17", U)
parts: tuple[Component, ...] = (
    TalkTwo(channel=surface, proton=h_out, internal=potassium_in, external=potassium_out),
    synthesis(surface, 0 * U / T, source="Optional mature dimer pulse."),
    degradation(surface, 0.05 / T, source="Assume TRAAK 20 T residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
