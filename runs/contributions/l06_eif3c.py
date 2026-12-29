"""Supply incomplete core sets in place of the eIF3i input scaffold.
Compare scanning with different eIF3c supply and fixed eIF3i and eIF3e.
Count c once in loaded module, scaffold, assembled and scanning states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_eif3i import incomplete
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreJoining(Component):
    source = (
        "Q99613 and PMC4135593 human eIF3 modules. Resolve c engagement "
        "with its d/k/l partners and association with the remaining core. "
        "Assume e and i added downstream for this pulse, one of each "
        "per complete set. Effective order only. Borrow eIF3e 2/(U T) "
        "association and 0.5/T departure before stable incorporation."
    )
    free: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=binding * free * partners,
                     per_cycle=[move(1, free, module), spend(1, partners)])
    split = cycle(rate=off * module, per_cycle=[move(1, module, free), form(1, partners)])
    join = cycle(rate=binding * module * remainder,
                 per_cycle=[move(1, module, joined), spend(1, remainder)], publish_extent=True)


free, partners, module, remainder = (
    cell.stock(cytosol, n, U) for n in (
        "free_eif3c", "eif3_dkl_sets", "eif3_cdkl", "eif3_abgfhm_sets",
    )
)
parts: tuple[Component, ...] = (
    CoreJoining(free=free, partners=partners, module=module, remainder=remainder, joined=incomplete),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, partners, module, remainder)}
