"""A finite cohort of MYO6-associated vesicle equivalents.

Both states use the cytosolic compartment. Membrane denotes association
at the cell surface, internal denotes a cytoplasmic vesicle. Start the
illustrative cohort entirely at the surface. Background amounts are unknown.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VesicleTraffic(Component):
    source = (
        "R03 MYO6 Q9UM54 rows 757909 and 757998 (IDA, coated endocytic "
        "and cytoplasmic vesicles), 757985 (TAS, plasma membrane), "
        "757942 and 757949 (ISS, endocytosis and actin-based movement). "
        "Hypothesize inward transfer proportional to available polymerized "
        "ACTB without consuming it. Pool all recycling into a passive reset "
        "of availability, with no motor assigned to return. Rates synthetic, "
        "energy implicit. Count vesicle equivalents, not individual motors."
    )
    # P98082 rows 355095 (IPI, MYO6 binding in coated vesicle) and 355141
    # (IMP, positive regulation of clathrin-dependent endocytosis). Assume
    # a linear enhancement of this route, with basal transport retained.
    adaptor: Stock = reads_amount(U)
    enhancement = parameter(1 / U, nonnegative=True)
    tracks: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    movement = parameter(0.8 / (U * T), nonnegative=True)
    reset = parameter(0.2 / T, nonnegative=True)
    # R03 Q9UM54 757944 (IMP, endocytosis) and 757941 (ISS, protein
    # transport). Assume mean load scales with accessible surface cargo.
    # Both flows use the same unshared inward rate. No uptake on return.
    exposed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(0.6 / U, nonnegative=True)
    inward_rate = movement * tracks * surface * (1 + enhancement * adaptor)
    uptake = flow(
        source=exposed, target=delivered, rate=inward_rate * capture * exposed,
        publish_total=True,
    )
    inward = flow(
        source=surface, target=inside, publish_total=True,
        rate=inward_rate,
    )
    recycle = flow(source=inside, target=surface, rate=reset * inside, publish_total=True)


membrane = cell.stock(cytosol, "myo6_surface_vesicles", U)
internal = cell.stock(cytosol, "myo6_internal_vesicles", U)
surface_cargo = cell.stock(cytosol, "myo6_surface_cargo", U)
internal_cargo = cell.stock(cytosol, "myo6_internalized_cargo", U)
traffic = VesicleTraffic(
    adaptor=pit, tracks=filament, surface=membrane, inside=internal,
    exposed=surface_cargo, delivered=internal_cargo,
)
parts: tuple[Component, ...] = (traffic,)
start: dict[Stock, Quantity] = {membrane: 1 * U, internal: 0 * U}
