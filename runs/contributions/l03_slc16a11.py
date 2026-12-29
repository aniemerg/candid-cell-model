"""Q8NCK7 RHEA:64720 PMID 28666119. Select the hepatic surface
fraction with basigin available. ER precursor must reach the surface
before it can exchange bath pyruvate with cytosolic LDH and MPC.
Assign no transport across the ER membrane in this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l03_mct2 import h_in, h_out, pyruvate, bath_pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HepaticPyruvateExchange(Component):
    source = (
        "Assume basigin-dependent trafficking with 2 T mean delay. "
        "Borrow MCT1 ordered proton binding, equal accessible volumes, "
        "unit buffer and cargo midpoints and 2/T saturated turnover. "
        "No MCT2 affinity or absolute pH assigned."
    )
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    traffic = flow(source=precursor, target=surface, rate=delivery * precursor)
    _weights = 1 * U * U + inside * (1 * U + bulk) + outside * (1 * U + bath)
    enter = cycle(rate=turnover * surface * outside * bath / _weights,
                  per_cycle=[move(1, bath, bulk), move(1, outside, inside)], publish_extent=True)
    leave = cycle(rate=turnover * surface * inside * bulk / _weights,
                  per_cycle=[move(1, bulk, bath), move(1, inside, outside)], publish_extent=True)


message, engaged, precursor, active = (
    cell.stock(cytosol, name, U) for name in (
        "slc16a11_mrna", "slc16a11_ribosomes", "er_slc16a11", "surface_slc16a11_basigin",
    )
)
production = tr.Translation(message=message, free=tr.free, engaged=engaged,
                            product=precursor).named("translate_slc16a11")
route = HepaticPyruvateExchange(precursor=precursor, surface=active, bulk=pyruvate,
                                 bath=bath_pyruvate, inside=h_in, outside=h_out)
parts: tuple[Component, ...] = (
    production, route, degradation(active, 0.1 / T, source="Borrow MCT1 10 T lifetime."),
)
# Compare MPC access at fixed external pyruvate with delayed delivery.
# Each net inward transfer adds one cytosolic proton equivalent.
start: dict[Stock, Quantity] = {x: 0 * U for x in (message, engaged, precursor, active)}
