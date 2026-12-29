"""Q7Z404 RHEA:29823. Human TMC4 expressed in HEK293T cells
(doi:10.1186/s12576-021-00807-z) supports voltage-activated anion
current. Restrict to chloride. At imposed positive voltage outward
current corresponds to chloride entry at equal ion concentrations.

Vary surface TMC4 at fixed extracellular chloride to compare the
driving force for NKCC1. In a mixed illustrative cohort the same
chloride can inhibit WNK4. No inference of native coexpression.
Track total chloride on both sides without predicting voltage.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glut1 import downhill
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TasteChloride(Component):
    source = (
        "Assume equal volumes and rapid gating. Set b=exp(F Vm/RT) "
        "to 3 (about +29 mV at 310 K). Use opening odds (b/3)^2 "
        "and normalized passive drive. Borrow BEST1 permeability."
    )
    channels: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    bias = parameter(3, within=(0.001, 100))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    _open = channels * bias * bias / (9 + bias * bias)
    _rate = permeability * _open / (1 + bias)
    inward = flow(source=bath, target=inside, rate=_rate * downhill.of(bias * bath, inside),
                  publish_total=True)
    outward = flow(source=inside, target=bath, rate=_rate * downhill.of(inside, bias * bath),
                   publish_total=True)


active = cell.stock(cytosol, "surface_tmc4", U)
route = TasteChloride(channels=active, inside=chloride_in, bath=chloride_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional taste-cell pulse."),
    degradation(active, 0.1 / T, source="Borrow BEST4 mean residence 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
