"""Compare SRP19 incorporation and downstream targeting at matched 7SL.
Track SRP68 across the intermediate and all later particles. Include
SRP72 starting at completion of the shared scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_srp19 import scaffold
from runs.nuclear_inventory import cell, nucleus


class LargeSrpModule(Component):
    source = (
        "O76094, PMC2119694 reconstituted 7S RNA binding by SRP68/72. "
        "Resolve one SRP68 first, then one SRP72 on the nuclear cohort. "
        "Assume 1/(U T) encounters matching SRP19 and 1/T loss of "
        "incomplete association. Keep subunits closed for this pulse. "
        "Hepatocyte half-lives 114.843 and 106.68 h PMID 29449567 do "
        "not resolve free nuclear SRP72 lifetime."
    )
    core: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * core * first, per_cycle=[move(1, core, partial), spend(1, first)])
    release = cycle(rate=off * partial, per_cycle=[move(1, partial, core), form(1, first)])
    join = cycle(rate=capture * partial * second,
                 per_cycle=[move(1, partial, complete), spend(1, second)], publish_extent=True)


core, first, second, partial = (
    cell.stock(nucleus, n, U) for n in ("7sl_srp9_14", "free_srp68", "free_srp72", "7sl_srp9_14_68")
)
parts: tuple[Component, ...] = (
    LargeSrpModule(core=core, first=first, second=second, partial=partial, complete=scaffold),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, first, second, partial)}
