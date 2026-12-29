"""R-HSA-2129385. Select MAGP-1 (MFAP2). PMID 11481325
supports interaction with fibrillin-1 and intact tropoelastin.
Assume sequential reversible occupancy on one newly deposited
N-terminal site, independent of the integrin contact. The ternary
state is an assumed limiting case. Reserve one intact precursor
patch away from fibulin-5 deposition during residence. Use the
LTBP4 1 T unit encounter and 2 T escape times. Count the ternary
state once for each partner. Compare LOXL1 substrate appearance at
matched C-terminal FBN1 processing and variable MAGP-1."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l05_fbn1 import amino
from runs.contributions.l02_ltbp4 import cargo
from runs.contributions.l09_turnover import Access


class FibrillinBridge(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * amino * free,
                 per_cycle=[move(1, amino, pair), spend(1, free)])
    escape = cycle(rate=off * pair, per_cycle=[move(1, pair, amino), form(1, free)])
    bridge = cycle(rate=association * pair * cargo,
                   per_cycle=[move(1, pair, held), spend(1, cargo)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, pair), form(1, cargo)])


free = cell.stock(cytosol, "matrix_free_mfap2", U)
pair = cell.stock(cytosol, "fbn1_mfap2", U)
held = cell.stock(cytosol, "fbn1_mfap2_tropoelastin", U)
reaction = FibrillinBridge(
    free=free,
    pair=pair,
    held=held,
    amino=amino,
    cargo=cargo,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=pair).named("fbn1_mfap2_access"),
    Access(pool=cargo).named("tropoelastin_patch_access"),
)
start: dict[Stock, Quantity] = {
    free: 0 * U,
    pair: 0 * U,
    held: 0 * U,
}
