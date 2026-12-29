"""PMID 23727834. CCDC28B binds SIN1 and supports mTORC2 assembly
or stability in mammalian cells. Test assisted assembly alongside
l05_rictor spontaneous association. Vary CCDC28B at matched free
SIN1 and RICTOR and compare AKT1 S473 marking. Do not attribute
cilia length control to this pathway. Bound SIN1 counts toward
both the assembly factor and SIN1 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_rictor import sin1, rictor, partners
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SinPresentation(Component):
    source = (
        "Assume reversible capture followed by RICTOR-dependent release "
        "of one pair. Order and reuse are provisional. Borrow RICTOR "
        "1 T unit-input assembly and 5 T residence. Allocate 2/T for "
        "competing basal assembly, dissociation and free factor loss."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    factor_access = share(factor, capacity=limit * factor, grant=proportional)
    client_access = share(client, capacity=limit * client, grant=proportional)
    partner_access = share(partner, capacity=limit * partner, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    capture = cycle(rate=binding * factor * client, per_cycle=[move(1, client, held), spend(1, factor)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, client), form(1, factor)])
    handoff = cycle(rate=binding * held * partner,
                    per_cycle=[move(1, held, pair), spend(1, partner), form(1, factor)], publish_extent=True)


factor = cell.stock(cytosol, "available_ccdc28b", U)
held = cell.stock(cytosol, "ccdc28b_sin1", U)
parts: tuple[Component, ...] = (
    SinPresentation(factor=factor, client=sin1, held=held, partner=rictor, pair=partners),
    synthesis(factor, 0 * U / T, source="Optional accessible CCDC28B supply."),
    degradation(factor, 0.05 / T, source="Assume 20 T unbound lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
