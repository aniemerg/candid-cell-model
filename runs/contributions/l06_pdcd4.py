"""Compare eIF4A1-supported scanning across matched PDCD4 pulses.
Count free + single + 2*double in helicase balance with existing
supply and loss. Count each occupied inhibitor once at either valency.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_eif4a import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HelicaseInhibition(Component):
    source = (
        "Q53EL6, PMID 19153607. Two binding modes permit a 1:2 complex "
        "and a single MA3 domain can inhibit translation. Approximate "
        "cytosolic capture as sequential, with bound helicases inactive "
        "and protected from free turnover. Assume equal unit association "
        "and 2 T mean dissociation steps over a closed inhibitor pulse. "
        "Allow three unit requests per T including free helicase loss. "
        "No separate scaffold block or isoform specificity inferred."
    )
    inhibitor: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(helicase, capacity=limit * helicase, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=binding * inhibitor * helicase,
                  per_cycle=[move(1, inhibitor, single), spend(1, helicase)])
    second = cycle(rate=binding * single * helicase,
                   per_cycle=[move(1, single, double), spend(1, helicase)], publish_extent=True)
    partial = cycle(rate=release * double, per_cycle=[move(1, double, single), form(1, helicase)])
    detach = cycle(rate=release * single, per_cycle=[move(1, single, inhibitor), form(1, helicase)])


free, single, double = (
    cell.stock(cytosol, name, U) for name in ("free_pdcd4", "pdcd4_eif4a1", "pdcd4_two_eif4a1")
)
binding = HelicaseInhibition(inhibitor=free, helicase=active, single=single, double=double)
parts: tuple[Component, ...] = (binding,)
start: dict[Stock, Quantity] = {free: 0 * U, single: 0 * U, double: 0 * U}
