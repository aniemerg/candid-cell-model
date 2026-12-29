"""Optional surface channel pulse feeds the existing calcium and MCU pools.

Use open_channels to specify the initially available PKD1L3-containing
cohort. Compare its cumulative entry with l03_uniporter.entry.uptake.extent.
The empty resting cohort says nothing about endogenous expression. Index
the extracellular aliquot under cytosol as an outside-facing state only.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PkdEntry(Component):
    source = (
        "R03 Q7Z443 rows 508675-7 and 508679 (ISS). Respect NOT rows "
        "508672-4: no taste or acid response inferred. doi:10.1038/"
        "s41467-021-25216-z, heteromeric channel structures and currents. "
        "Use calcium permeability and calcium-dependent inactivation for "
        "an already opened PKD1L3/PKD2L1 population. Assume inward drive "
        "throughout, other permeant ions buffered, no obligatory cotransport. "
        "For a short pulse neglect synthesis, retirement and reopening. "
        "Set unit-pool entry and closure to comparable one-T timescales "
        "so depletion and inactivation compete. Amounts proxy local exposure."
    )
    conducting: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    feedback = parameter(1 / (U * T), nonnegative=True)
    enter = flow(
        source=outside, target=inside, rate=permeability * conducting * outside, publish_total=True,
    )
    inactivate = flow(source=conducting, target=refractory, rate=feedback * conducting * inside)


open_channels = cell.stock(cytosol, "pkd1l3_pkd2l1_open", U)
inactive = cell.stock(cytosol, "pkd1l3_pkd2l1_inactivated", U)
bath = cell.stock(cytosol, "external_calcium_aliquot", U)
entry = PkdEntry(conducting=open_channels, refractory=inactive, outside=bath, inside=calcium)
parts: tuple[Component, ...] = (entry,)
start: dict[Stock, Quantity] = {open_channels: 0 * U, inactive: 0 * U, bath: 1 * U}
