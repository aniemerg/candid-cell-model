"""Q9UPY8, PMID 26323690. EB3 binds TTBK2 and relieves
autoinhibition at growing ends in migrating cells. Interpret l01_kif2a
as rapid background targeting by EB1. Explicit EB3 complexes subtract
from that kinase pool and from free TTBK2 available for CEP83.

Compare early KIF2A marking and shortening at matched total kinase
with and without EB3. Each complex counts once toward TTBK2 and once
toward EB3 dimer. Lattice reports end opportunity as in l01_kif2a,
without immobilizing a dimer of tubulin. Require lattice throughout.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_kif2a import active, marked, polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_cp110 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndKinase(Component):
    source = __doc__
    eb3: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Assume one TTBK2 per EB3 dimer with 1 T residence, unit
    # association at 1 U, competing with free kinase turnover.
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * eb3 * free,
                    per_cycle=[move(1, free, recruited), spend(1, eb3)])
    release = cycle(rate=off * recruited,
                    per_cycle=[move(1, recruited, free), form(1, eb3)])
    # Borrow l01_kif2a lattice dependence. Assume a twofold effective
    # transfer advantage for stably associated versus transient kinase.
    transfer = parameter(2 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * recruited * motor * atp * lattice / (1 * U + lattice),
                 per_cycle=[move(1, motor, product), move(1, atp, adp)], publish_extent=True)


eb3 = cell.stock(cytosol, "mapre3_dimer", U)
recruited = cell.stock(cytosol, "mapre3_dimer_ttbk2", U)
parts: tuple[Component, ...] = (
    EndKinase(eb3=eb3, free=kinase, recruited=recruited, lattice=polymer,
              motor=active, product=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {eb3: 0 * U, recruited: 0 * U}
