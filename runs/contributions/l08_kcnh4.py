"""Q9UQ05 RHEA:29463, human neuronal BEC2 (PMID 10455180).
Use rat elk1 as a gating proxy (PMC2231163 Fig 2). At 0 mV the
activation time constant was 676 ms. Midpoint 9.3 mV and slope
magnitude 13.1 mV imply a normalized conductance of approximately
0.33 at 0 mV. Approximate this as open fraction. No inherited BEC1
inactivation or neuronal voltage trajectory.

At fixed available tetramers compare an initially shut population
to a pre-equilibrated population and follow Na/K pump use. Count
four chains per available or retired channel. One outward potassium
leaves cytosol and enters bath under imposed outward drive.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Bec2(Component):
    source = (
        "Represent slow relaxation as 1 T without global millisecond "
        "calibration. Match Kv1.5 open transfer and permit at most one "
        "pool/T per gating state including retirement."
    )
    shut: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    relaxation = parameter(1 / T, nonnegative=True)
    fraction = parameter(0.33, within=(0, 1))
    limit = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    available = share(shut, capacity=limit * shut, grant=proportional)
    conducting = share(opened, capacity=limit * opened, grant=proportional)
    activate = flow(source=shut, target=opened, rate=relaxation * fraction * shut)
    close = flow(source=opened, target=shut, rate=relaxation * (1 - fraction) * opened)
    release = flow(source=inside, target=outside, rate=permeability * opened * inside, publish_total=True)


shut = cell.stock(cytosol, "surface_kcnh4_shut", U)
opened = cell.stock(cytosol, "surface_kcnh4_open", U)
parts: tuple[Component, ...] = (
    Bec2(shut=shut, opened=opened, inside=potassium_in, outside=potassium_out),
    synthesis(shut, 0 * U / T, source="Optional neuronal delivery."),
    *(degradation(state, 0.05 / T, source="Assume Kv1.5 20 T residence.") for state in (shut, opened)),
)
start: dict[Stock, Quantity] = {shut: 0 * U, opened: 0 * U}
