"""O43246 RHEA:73011. Human SLC7A4 uptake, PMID 41904136 Fig 3c,
supports enhanced leucine transport under more acidic extracellular
conditions. Use only that direction of regulation. Do not transfer
ornithine specificity from the plant homolog or assume H cotransport.

Compare LAT2-dependent surface protein completion at matched bath
leucine with different initial external proton equivalents. MCT1
and other transporters can change that signal. Every SLC7A4 transfer
preserves the combined free leucine amount on the two sides.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l11_lat2 import outside_leu, leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CatFour(Component):
    source = (
        "Assume equal volumes and symmetric transport with a 1 U "
        "substrate midpoint at the LAT2 reference. Map proton equivalents "
        "monotonically to a twofold permeability range with 1 U midpoint, "
        "without computing pH. Borrow CAT1 maximal turnover of 1/T."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    basal = parameter(0.5, within=(0, 1))
    _gate = basal + (1 - basal) * proton / (proton + 1 * U)
    _rate = turnover * carrier * _gate / (external + internal + 1 * U)
    enter = flow(source=external, target=internal, rate=_rate * downhill.of(external, internal),
                 publish_total=True)
    leave = flow(source=internal, target=external, rate=_rate * downhill.of(internal, external),
                 publish_total=True)


carrier = cell.stock(cytosol, "surface_slc7a4", U)
route = CatFour(carrier=carrier, external=outside_leu, internal=leucine, proton=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional mature membrane cohort."),
    degradation(carrier, 0.1 / T, source="Borrow CAT1 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
