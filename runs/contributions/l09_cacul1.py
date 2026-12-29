"""Q86Y37, PMID 26238671. Human cell assays identify CACUL1
association with CUL3-KEAP1 and decreased NRF2 ubiquitination.
Model one possible kinetic explanation. Pause the open complex
without preventing initial substrate binding. Assume NRF2 can
escape before closure as in l09_keap1. Compare free NRF2 and
commitment at matched ligase and donor. Count paused in all
three partner totals, including both CUL3 arms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_keap1 import ligase, single, factor, engage
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaculPause(Component):
    source = (
        "Assume 1 T encounter at unit CACUL1 and 2 T residence. "
        "Use existing NRF2 escape rate as the competing resolution. "
        "Assume loss of client also releases the regulator. No "
        "direct CACUL1 enzymatic activity or CDK effects assigned."
    )
    regulator: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    associate = cycle(rate=binding * regulator * opened,
                      per_cycle=[move(1, opened, paused), spend(1, regulator)])
    release = cycle(rate=off * paused, per_cycle=[move(1, paused, opened), form(1, regulator)])
    escape = cycle(rate=engage.escape * paused,
                   per_cycle=[move(1, paused, ligase), form(1, client), form(1, regulator)],
                   publish_extent=True)


regulator = cell.stock(cytosol, "available_cacul1", U)
paused = cell.stock(cytosol, "cacul1_keap1_nfe2l2", U)
parts: tuple[Component, ...] = (
    CaculPause(regulator=regulator, opened=single, paused=paused, client=factor, ligase=ligase),
    Access(pool=paused).named("cacul1_paused_access"),
)
start: dict[Stock, Quantity] = {regulator: 0 * U, paused: 0 * U}
