"""Q401N2 RHEA:34963. Human ZACN surface homopentamers.
PMID 26872532 supports Na and K permeability. PMC10513076 Table 2,
human ZAC in oocytes, zinc midpoint 0.71 mM and Hill slope 2.6.
Use 71 U at the ZIP1 extracellular 10 µM/U mapping and round slope
to three. Thus ordinary small ZIP4 pulses give very little opening.
No native concentration inferred. Exclude proton and copper gating,
divalent inhibition and spontaneous currents.

Compare pump demand with different ZIP4 withdrawal at fixed initial
external zinc and opposed sodium and potassium gradients. Each ion
is conserved across the two sides, without fixed coupling or zinc
transport. Assume negligible zinc held on these rare channels.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_zip4 import outside
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincGatedPassage(Component):
    source = (
        "Assume equal ion permeabilities at Kv1.5 scale, equal effective "
        "volumes and zero voltage. Ignore desensitization."
    )
    channel: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    half = parameter(71 * U, within=(0.001, 1000))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _weight = zinc * zinc * zinc
    _rate = permeability * channel * _weight / (half * half * half + _weight)
    entry = flow(source=external, target=internal, rate=_rate * downhill.of(external, internal),
                 publish_total=True)
    exit_ion = flow(source=internal, target=external, rate=_rate * downhill.of(internal, external),
                    publish_total=True)


surface = cell.stock(cytosol, "surface_zacn", U)
parts: tuple[Component, ...] = (
    ZincGatedPassage(channel=surface, zinc=outside, internal=sodium_in, external=sodium_out).named("zacn_na"),
    ZincGatedPassage(channel=surface, zinc=outside, internal=potassium_in, external=potassium_out).named("zacn_k"),
    synthesis(surface, 0 * U / T, source="Optional mature pentamer delivery."),
    degradation(surface, 0.1 / T, source="Assume Kir2.1 10 T surface residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
