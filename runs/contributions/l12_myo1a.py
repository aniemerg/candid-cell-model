"""Redistribute one synthetic unit of MYO1A, initially all available."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalExchange(Component):
    source = (
        "R03 Q9UBC5 MYO1A cytoplasm and cortical actin localization (IDA "
        "734446, 734461), filament binding (IBA 860828). Assume bulk ACTB "
        "polymer amount scales with accessible cortical tracks. Recruitment "
        "does not consume actin or reserve sites. Release pools all routes "
        "back to available motor. Both rates are illustrative. No cargo, "
        "stepping or nucleotide accounting."
    )
    tracks: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.4 / T, nonnegative=True)
    recruit = flow(source=available, target=recruited,
                   rate=capture * tracks * available, publish_total=True)
    release = flow(source=recruited, target=available,
                   rate=escape * recruited, publish_total=True)


free = cell.stock(cytosol, "myo1a_available", U)
cortical = cell.stock(cytosol, "myo1a_cortical", U)
exchange = CorticalExchange(tracks=filament, available=free, recruited=cortical)
parts: tuple[Component, ...] = (exchange,)
start: dict[Stock, Quantity] = {free: 1 * U, cortical: 0 * U}
