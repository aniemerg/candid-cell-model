"""Follow a synthetic cohort of surface proteins through MYO6-linked uptake.

The two states share the cytosol inventory for bookkeeping. Begin with one
unit entirely at the surface, without inferring background protein amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_myosin import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CargoUptake(Component):
    source = (
        "R03 Q9UM54 rows 757944 (IMP, endocytosis), 757941 (ISS, intracellular "
        "protein transport) and 757909 (IDA, colocalization with clathrin-coated "
        "endocytic vesicles). Assume internal MYO6 vesicle abundance proxies "
        "ongoing uptake capacity for generic cargo. This illustrative rate "
        "uses occupancy, so it can persist after inward traffic stops. "
        "No specific cargo binding, loading stoichiometry or recycling inferred."
    )
    vesicles: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    uptake = flow(
        source=exposed, target=delivered, rate=capture * vesicles * exposed,
        publish_total=True,
    )


surface = cell.stock(cytosol, "myo6_surface_cargo", U)
internalized = cell.stock(cytosol, "myo6_internalized_cargo", U)
transport = CargoUptake(vesicles=internal, exposed=surface, delivered=internalized)
parts: tuple[Component, ...] = (transport,)
start: dict[Stock, Quantity] = {surface: 1 * U, internalized: 0 * U}
