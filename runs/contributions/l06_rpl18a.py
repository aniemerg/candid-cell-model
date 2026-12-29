"""Compare RPL4 delivery with a competing RPL18A pulse. Free, held
and delivered stocks conserve RPL18A. Each import releases one nuclear
cargo and transfers one KPNB1 to the shared Ran-bound return state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l06_parp16 import target
from runs.contributions.l08_kpna1 import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class DirectRibosomalImport(Component):
    source = (
        "Q02543 and PMID 11823430 Fig 4A support importin beta and "
        "importin 9b import. Resolve beta only, one cargo per carrier. "
        "Borrow 1 T unit-input capture and delivery from the RPL4 pulse, "
        "with reversible capture and Ran-dependent cargo release pooled "
        "into delivery. Leave nuclear cargo available before assembly. "
        "No turnover on the short redistribution interval."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * carrier * cargo,
                    per_cycle=[move(1, cargo, bound), spend(1, carrier)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, cargo), form(1, carrier)])
    enter = cycle(rate=transit * bound * ran,
                  per_cycle=[move(1, bound, delivered), move(1, ran, returning)], publish_extent=True)


cargo = cell.stock(cytosol, "free_rpl18a", U)
loaded = cell.stock(cytosol, "kpnb1_rpl18a", U)
delivered = cell.stock(nucleus, "free_rpl18a", U)
route = DirectRibosomalImport(cargo=cargo, carrier=target, bound=loaded, ran=ran_gtp,
                              returning=complexed, delivered=delivered)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U, delivered: 0 * U}
