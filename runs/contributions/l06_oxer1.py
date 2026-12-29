"""Compare a surface 5-oxo-ETE pulse against absent lipid at fixed Gi2.
Track S1PR1 exchange under coactivation. Each receptor retains one lipid
until release. Each activation exchanges one GTP for one GDP and preserves
total Gi2 including GTP-bound and downstream complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxoeicosanoidResponse(Component):
    source = (
        "R03 Q8TDS5 GO:0007193 and IUPHAR OXER1 object 271, human "
        "5-oxo-ETE agonism with Gi coupling. Gi2 isoform and coexpression "
        "with S1PR1 assumed. Borrow S1PR1 illustrative binding 1/(U T), "
        "release 0.5/T and exchange 1/(U^2 T). Hold receptor total fixed "
        "during redistribution. No direct second cyclase inhibition term."
    )
    lipid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=binding * lipid * free,
                    per_cycle=[spend(1, lipid), spend(1, free), form(1, engaged)])
    detach = cycle(rate=release * engaged,
                   per_cycle=[spend(1, engaged), form(1, lipid), form(1, free)])
    activate = cycle(rate=exchange * engaged * ready * donor,
                     per_cycle=[move(1, ready, signal), move(1, donor, released)],
                     publish_extent=True)


lipid = cell.stock(cytosol, "outside_5_oxo_ete", U)
free = cell.stock(cytosol, "surface_oxer1", U)
bound = cell.stock(cytosol, "occupied_oxer1", U)
parts: tuple[Component, ...] = (
    OxoeicosanoidResponse(lipid=lipid, free=free, engaged=bound, ready=resting,
                          signal=active, donor=gtp, released=gdp),
)
start: dict[Stock, Quantity] = {lipid: 0 * U, free: 0 * U, bound: 0 * U}
