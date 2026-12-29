"""Q6PID8. PMID 39548056 Fig 5 and supplementary table 4
study ubiquitin binding at the KLHDC10 recognition surface. Test
transient competition with the existing extracted peptide input
as an illustrative limit. No inference that free ubiquitin is
degraded in cells. Distinguish pocket occupancy from E2 delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_klhdc10 import active
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UbOccupancy(Component):
    source = (
        "Assume one mature modifier per idle ligase. Borrow 1 T "
        "binding and dissociation at unit inputs from KLHDC10 client "
        "handling. Assay affinity cannot fix the concentration per U. "
        "Vary access from zero to one at fixed free Ub to compare "
        "UBA6 adenylation and initial client capture."
    )
    free: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    access = parameter(0, within=(0, 1))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=access * binding * free * modifier,
                 per_cycle=[move(1, free, occupied), spend(1, modifier)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, free), form(1, modifier)])


# Count occupied in both mobile ubiquitin and CRL2-KLHDC10 with ELOB/C.
occupied = cell.stock(cytosol, "klhdc10_nonconjugated_ubiquitin", U)
route = UbOccupancy(free=active, modifier=ubiquitin, occupied=occupied)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {occupied: 0 * U}
