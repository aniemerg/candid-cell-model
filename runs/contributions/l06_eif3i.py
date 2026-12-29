"""Move part of the eIF3 scaffold pulse into incomplete sets. Follow
DHX29-sensitive scanning with equal eIF3e input. Count i in each new
scaffold, assembled particle and scanning state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_eif3e import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeripheralCompletion(Component):
    source = (
        "Q13347 PMID 17581632 and 25849773 human eIF3. Assume one "
        "eIF3i per available b/g-containing set before eIF3e recruitment. "
        "Effective assembly order only. Borrow eIF3e encounter 2/(U T). "
        "PMID 29449567 hepatocyte protein half-lives 61.221 and 64.608 h "
        "are gene-level observations. Keep this brief assembly cohort "
        "closed without converting hours to T or assigning free decay."
    )
    free: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * free * incomplete,
                 per_cycle=[move(1, incomplete, complete), spend(1, free)], publish_extent=True)


free = cell.stock(cytosol, "free_eif3i", U)
incomplete = cell.stock(cytosol, "eif3_without_i_e", U)
parts: tuple[Component, ...] = (PeripheralCompletion(free=free, incomplete=incomplete, complete=scaffold),)
start: dict[Stock, Quantity] = {free: 0 * U, incomplete: 0 * U}
