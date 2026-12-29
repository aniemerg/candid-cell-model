"""A finite eIF2 cohort can restore additional initiation capacity.

R03 CPX-2716 Description (ECO:0000353) links eIF2 to 40S recruitment,
GTP hydrolysis at start recognition and GDP exchange by eIF2B (CPX-429).
We charge one factor turnover in advance per recovered capacity unit on
this route. This pools recruitment and later hydrolysis into one accounting
step, even if the capacity stays unused. It cannot predict nucleotide use
or the number of actual starts. The existing basal return stays implicit.
Rates, initial amounts and this allocation rule are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions import l05_readiness, translation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FactorExchange(Component):
    source = (
        "CPX-2716 Description. Assume one ready eIF2 equivalent per additional "
        "40S recovery, with eIF2B activity pooled into first-order recycling. "
        "Nucleotides and initiator tRNA are implicit."
    )
    waiting: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    recover = cycle(
        rate=recruitment * waiting * ready,
        per_cycle=[spend(1, waiting), spend(1, ready), form(1, free), form(1, spent)],
        publish_extent=True,
    )
    recharge = flow(
        source=spent, target=ready, rate=recycling * spent, publish_total=True,
    )


ready = cell.stock(cytosol, "eif2_ready", U)
spent = cell.stock(cytosol, "eif2_spent", U)
exchange = FactorExchange(
    waiting=l05_readiness.waiting, free=translation.free, ready=ready, spent=spent,
)
parts: tuple[Component, ...] = (exchange,)
# Start the entire illustrative factor cohort ready for use.
start: dict[Stock, Quantity] = {ready: 0.125 * U, spent: 0 * U}
