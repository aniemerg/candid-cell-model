"""POC5-dependent luminal retention of augmin and gamma-TuRC.

Q8NA72. doi:10.1038/s41467-021-26252-5 identifies POC5-dependent
augmin and gamma-TuRC localization in human centrioles. Use preformed
centrin-bound POC5 tetramers following doi:10.1038/s41467-024-54247-5.
Supply interphase augmin separately from spindle-associated l12_tpx2.
Do not assign nucleation to lumenal rings.

At fixed gamma and BRSK1 vary POC5 and compare centrosomal gamma
phosphorylation and tubulin incorporation. Count a tetramer in all
scaffold states, an augmin in both complexes and fourteen gamma
equivalents only in the final state. No new tubulin supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LumenalCapture(Component):
    source = (
        "Assume one effective position per resident POC5 tetramer, "
        "one augmin set then one assembled ring. Borrow 14 gamma per "
        "ring (PMID 38609661), 1 T unit encounters and 2 T residence "
        "from NME7. Use the existing shared recruitable gamma cohort."
    )
    scaffold: Stock = reads_amount(U)
    augmin: Stock = reads_amount(U)
    dock: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=bind * scaffold * augmin,
                     per_cycle=[move(1, scaffold, dock), spend(1, augmin)])
    split = cycle(rate=off * dock, per_cycle=[move(1, dock, scaffold), form(1, augmin)])
    capture = cycle(rate=bind * dock * pool / 14,
                    per_cycle=[move(1, dock, held), spend(14, pool)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, dock), form(14, pool)])


scaffold, augmin, dock, held = (cell.stock(cytosol, name, U) for name in (
    "resident_poc5_centrin_tetramer", "interphase_augmin", "poc5_augmin", "poc5_augmin_gamma_ring",
))
parts: tuple[Component, ...] = (
    LumenalCapture(scaffold=scaffold, augmin=augmin, dock=dock, pool=gamma, held=held),
    Access(pool=dock).named("poc5_augmin_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, augmin, dock, held)}
