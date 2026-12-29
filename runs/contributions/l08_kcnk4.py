"""Q9NYG8 RHEA:29463. Human TRAAK dimer, PMC3329120.
FEBS Lett doi:10.1016/S0014-5793(00)01388-0 Fig 5 reports 630%
potentiation at 10 µM free arachidonic acid, 0 mV. Interpret as
6.3-fold total current. Assume Hill slope one and use the 1.2 µM
patch EC50 summarized in doi:10.1038/s41467-026-79816-8.
Preparation dependence is large. Use only a fixed outward drive
and membrane tension with rapid lipid partition, no acid consumption.

Compare Na/K pump demand as ALOX12 depletes a matched free acid pulse
in a conditional coexpression scenario. The K sum across the surface
is invariant under channel flux. Two chains per supplied or lost dimer.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Traak(Component):
    source = (
        "Use ALOX12 mapping 12.6 µM/U. Assume peak permeability at "
        "saturation matches Kv1.5, basal rate scaled by the inferred "
        "saturation gain of 1 + (6.3 - 1) * (10 + 1.2)/10."
    )
    channel: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter((1.2 / 12.6) * U, within=(0.001, 1000))
    gain = parameter(5.936, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _gate = (1 + gain * lipid / (half + lipid)) / (1 + gain)
    efflux = flow(source=inside, target=outside, rate=permeability * channel * inside * _gate,
                  publish_total=True)


surface = cell.stock(cytosol, "surface_traak", U)
parts: tuple[Component, ...] = (
    Traak(channel=surface, lipid=acid, inside=potassium_in, outside=potassium_out),
    synthesis(surface, 0 * U / T, source="Optional pulse of mature surface dimers."),
    degradation(surface, 0.05 / T, source="Assume Kv1.5 20 T mean residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
