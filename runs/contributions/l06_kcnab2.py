"""Optional in vitro-like cytosolic carbonyl pulse.

Compare catalysis on and off with identical NADPH binding. Follow free
NADPH and TXNRD1 turnover. Include both protein-bound cofactors in the
NADP balance. Sum three protein forms and separately substrate + acetol.
No endogenous substrate assignment or effect on K currents inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KvReduction(Component):
    source = (
        "Q13303 rows 399093-94 (ISS, IEA), RHEA:27986 reverse, cytoplasmic "
        "face. UniProt Q13303 lists methylglyoxal by similarity in vitro. "
        "PMC2603305 isolated Kv beta2 binding and reduction experiments "
        "motivate separate cofactor states. Assume tight binding, buffered "
        "protons and slow exchange after chemistry. Times are illustrative "
        "in T. No physiological affinity or channel stoichiometry inferred."
    )
    empty: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    carbonyl: Stock = reads_amount(U)
    acetol: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=association * empty * donor,
        per_cycle=[move(1, empty, reduced), spend(1, donor)], publish_extent=True,
    )
    reduce = cycle(
        rate=activity * reduced * carbonyl,
        per_cycle=[move(1, reduced, oxidized), move(1, carbonyl, acetol)], publish_extent=True,
    )
    recycle = cycle(
        rate=exchange * oxidized,
        per_cycle=[move(1, oxidized, empty), form(1, released)], publish_extent=True,
    )


empty = cell.stock(cytosol, "kcnab2_apo", U)
reduced = cell.stock(cytosol, "kcnab2_nadph", U)
oxidized = cell.stock(cytosol, "kcnab2_nadp", U)
carbonyl = cell.stock(cytosol, "methylglyoxal", U)
acetol = cell.stock(cytosol, "hydroxyacetone", U)
reaction = KvReduction(empty=empty, reduced=reduced, oxidized=oxidized, donor=nadph,
                       released=nadp, carbonyl=carbonyl, acetol=acetol)
parts: tuple[Component, ...] = (reaction,)
# Supply a closed cohort of apo sites and methylglyoxal explicitly. Neglect
# protein replacement during the cofactor pulse to isolate recycling.
start: dict[Stock, Quantity] = {
    empty: 0 * U, reduced: 0 * U, oxidized: 0 * U, carbonyl: 0 * U, acetol: 0 * U,
}
