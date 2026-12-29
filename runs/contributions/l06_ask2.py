"""Follow ASK1 reset at fixed thioredoxin with and without ASK2.
Count one ASK1 in each heteromer plus the two existing free states.
Only free ASK2 undergoes rapid loss. End at the shared ASK1 cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dusp12 import active, inactive
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ask2Transfer(Component):
    source = (
        "O95382 PMID 17210579 heteromer stabilization and direct ASK1 "
        "phosphorylation in kinase assays. Assume a competent 1:1 unit "
        "upon capture, one effective ASK1 activation mark matching "
        "l08_dusp12, buffered Mg and rapid product release. Assume "
        "1 T unit-input binding, 2 T escape, 2 T transfer at 1 U ATP."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U*T), nonnegative=True)
    capture = cycle(rate=bind * free * client, per_cycle=[move(1, free, pair), spend(1, client)])
    escape = cycle(rate=off * pair, per_cycle=[move(1, pair, free), form(1, client)])
    mark = cycle(rate=activity * pair * atp,
                 per_cycle=[move(1, pair, free), form(1, product), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "free_ask2", U)
pair = cell.stock(cytosol, "ask2_ask1_heteromer", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U/T, source="Conditional cytosolic ASK2 supply."),
    degradation(free, 0.5/T, source="Assume orphan ASK2 lifetime of one 2 T encounter interval."),
    Access(pool=free).named("ask2_access"),
    Access(pool=pair).named("ask2_ask1_access"),
    Access(pool=inactive).named("inactive_ask1_access"),
    Ask2Transfer(free=free, client=inactive, pair=pair, product=active, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U}
