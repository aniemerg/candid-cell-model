"""Resolve DRC5/6 availability during N-DRC completion.

Q5JU00, Reactome R-HSA-9993560. PMC6859327 supports DRC5/6 as
associated components on the Chlamydomonas scaffold. Transfer the
pair to a human motile ciliary cohort. Assume DRC5 before DRC6
after DRC3 engagement, not obligatory for other scaffold functions.

Supply DRC5, DRC6 and residual partners instead of l12_drc3.rest.
Compare DNAH7 recruitment at varied DRC5 and fixed DRC6. Count both
intermediates toward DRC5, DRC3 and upstream scaffold components,
and the second toward DRC6. Each completed and installed unit holds
one allotment of each. No new doublet or motor supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_drc3 import occupied
from runs.contributions.l12_ccdc39 import drc
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class LinkerCompletion(Component):
    source = (
        "Borrow DRC3 contact at 1 T per unit partner, 2 T dwell and "
        "2/T competing access. Assume one each DRC5 and DRC6 and "
        "irreversible completion with the remaining matched set."
    )
    scaffold: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load5 = cycle(rate=bind * scaffold * five,
                  per_cycle=[move(1, scaffold, first), spend(1, five)])
    lose5 = cycle(rate=off * first, per_cycle=[move(1, first, scaffold), form(1, five)])
    load6 = cycle(rate=bind * first * six, per_cycle=[move(1, first, second), spend(1, six)])
    lose6 = cycle(rate=off * second, per_cycle=[move(1, second, first), form(1, six)])
    finish = cycle(rate=bind * second * rest,
                   per_cycle=[move(1, second, ready), spend(1, rest)], publish_extent=True)


five, six, first, second, rest = (cell.stock(cilium, name, U) for name in (
    "free_drc5", "free_drc6", "ndrc_9103_5", "ndrc_9103_56", "ndrc_remaining_after_910356",
))
parts: tuple[Component, ...] = (
    LinkerCompletion(scaffold=occupied, five=five, six=six, first=first, second=second, rest=rest, ready=drc).named("drc5_linkercompletion"),
    Access(pool=first).named("drc5_access"),
    Access(pool=second).named("drc56_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, six, first, second, rest)}
