"""Optional pregnancy-associated placental lactogen at a target cell.
Compare endosomal PRL at fixed PRL input as extracellular CSH1 rises.
Count one PRLR in single and two in paired. Stop before internalization
of the CSH1 cohort, with one hormone per occupied state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prl import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LactogenBinding(Component):
    source = (
        "P0DML2 PMID 2040614 human placental lactogen binding to human "
        "PRLR ectodomain requires zinc for tight binding. Condition on "
        "zinc-replete medium, buffered at receptor scale. Borrow two "
        "ordered contacts from PRL PMID 15504038 and l12_prl capture "
        "1/(U T), off 0.5/T. Apply reversible rates to both steps "
        "without assuming equal measured affinities. Omit weak GHR route."
    )
    hormone: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=capture * hormone * free,
                  per_cycle=[move(1, hormone, single), spend(1, free)])
    release = cycle(rate=off * single, per_cycle=[move(1, single, hormone), form(1, free)])
    second = cycle(rate=capture * single * free,
                   per_cycle=[move(1, single, paired), spend(1, free)], publish_extent=True)
    open_pair = cycle(rate=off * paired, per_cycle=[move(1, paired, single), form(1, free)])


offered, single, paired = (cell.stock(cytosol, name, U) for name in (
    "outside_csh1", "csh1_one_prlr", "csh1_two_prlr"))
parts: tuple[Component, ...] = (
    LactogenBinding(hormone=offered, free=receptor, single=single, paired=paired),
    Access(pool=single).named("csh1_single_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (offered, single, paired)}
