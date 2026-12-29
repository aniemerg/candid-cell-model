"""PMID 35614220 and doi:10.1083/jcb.202210019. Loss of
PYURF reduces NDUFAF5 stability. Model stabilization of newly
imported protein at the matrix face as a protected maturation
interval. Retain a slower unaided path and assume permissive
NDUFAF8. Neither direct chemistry by PYURF nor exclusive
dependence on PYURF is inferred.

Replace some initial l03_ndufs8.ndufaf5 by labile input. Compare
NDUFS7 modification and Q assembly with matched cluster supply.
Count one of each protein in held. Only released NDUFAF5 enters
the existing hydroxylation rate. Include both free losses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ndufs8 import ndufaf5
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyurfProtection(Component):
    source = (
        "Borrow Q assembly 1 T encounters at unit pools, 1 T protected "
        "residence. Assume unaided maturation takes 4 T on average, "
        "twice the unprotected lifetime. No measured half-life implied."
    )
    helper: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * helper * client,
                 per_cycle=[move(1, client, held), spend(1, helper)])
    finish = cycle(rate=release * held,
                   per_cycle=[move(1, held, mature), form(1, helper)], publish_extent=True)
    spontaneous = flow(source=client, target=mature, rate=basal * client)


helper, client, held = states = tuple(cell.stock(matrix, name, U) for name in (
    "available_pyurf", "labile_ndufaf5", "pyurf_ndufaf5",
))
parts: tuple[Component, ...] = (
    Access(pool=helper).named("pyurf_access"),
    Access(pool=client).named("ndufaf5_maturation_access"),
    PyurfProtection(helper=helper, client=client, held=held, mature=ndufaf5),
    synthesis(helper, 0 * U / T, source="Conditional matrix PYURF delivery."),
    synthesis(client, 0 * U / T, source="Conditional immature NDUFAF5 import."),
    degradation(client, 0.5 / T, source=PyurfProtection.source),
    degradation(helper, 0.05 / T, source="Assume stable 20 T free helper lifetime."),
    degradation(ndufaf5, 0.05 / T, source="Assume tenfold longer lifetime after maturation."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
