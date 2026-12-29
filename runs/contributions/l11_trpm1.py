"""Optional conducting TRPM1 competes for the PKD calcium aliquot.

Start with one U of conducting channels to follow a transient population.
The default resting comparison has no tracked pulse. Extra entry can both
feed mitochondrial uptake and accelerate inactivation of open PKD channels.
External zinc is a buffered exposure, distinct from the lysosomal cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import IonAccess
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrpmEntry(Component):
    source = (
        "R03 Q7Z4N2 row 509297 (IDA). PMC3069426 HEK cell recordings "
        "support calcium permeation and extracellular zinc inhibition for "
        "TRPM1-containing pores. Borrow the direction and inhibition only. "
        "Assume inward drive, no obligatory counterion, other ions buffered. "
        "Adopt the illustrative PKD entry rate with one U of zinc exposure "
        "giving half entry. Neither U nor T is experimentally calibrated."
    )
    channels: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    zinc = parameter(0 * U, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    entry = flow(
        source=outside, target=inside,
        rate=permeability * channels * outside / (1 + sensitivity * zinc), publish_total=True,
    )


channels = cell.stock(cytosol, "conducting_surface_trpm1", U)
entry = TrpmEntry(channels=channels, outside=bath, inside=calcium)
supply = synthesis(channels, 0 * U / T, source="No additional conducting channels after the pulse.")
loss = degradation(channels, 0.1 / T, source="Borrow 10 T surface residence from l10_nak.")
parts: tuple[Component, ...] = (
    entry, supply, loss, IonAccess(ion=bath).named("external_calcium_access"),
)
start: dict[Stock, Quantity] = {channels: 0 * U}
