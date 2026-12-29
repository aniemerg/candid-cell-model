"""R-HSA-2424243. Human SPARC C-terminal EF-hand pair
(doi:10.1038/nsb0196-67), calcium-dependent matrix binding
(PMID 2745554). Select two-site loading before type I capture,
lumping partially loaded intermediates. Omit acidic low-affinity
sites and mineral binding. Follow an optional initially unloaded pulse.

At 1 U calcium assume loading 1/T and 10 T residence before release
from free SPARC. Borrow 1/(U T) and 4 T collagen contact from BGN.
Use the shared calcium aliquot and LOXL4 access to native collagen.
Count two calcium in each loaded or bound state. Added SPARC can
reduce free calcium for entry and collagen available to IBSP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OsteonectinBinding(Component):
    source = __doc__
    apo: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    unloading = parameter(0.1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(holo, capacity=limit * holo, grant=proportional)
    load = cycle(rate=loading * apo * calcium * calcium,
                 per_cycle=[move(1, apo, holo), spend(2, calcium)], publish_extent=True)
    unload = cycle(rate=unloading * holo, per_cycle=[move(1, holo, apo), form(2, calcium)])
    bind = cycle(rate=capture * holo * site,
                 per_cycle=[move(1, holo, bound), spend(1, site)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, holo), form(1, site)])


apo = cell.stock(cytosol, "matrix_sparc_apo", U)
holo = cell.stock(cytosol, "matrix_sparc_two_ca", U)
bound = cell.stock(cytosol, "matrix_sparc_two_ca_collagen_i", U)
route = OsteonectinBinding(apo=apo, calcium=bath, holo=holo, site=collagen, bound=bound)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, holo, bound)}
