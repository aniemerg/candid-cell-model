"""Follow ACTN1 capture and PLC substrate as free SDC4 changes.
Count one phosphoinositide in both occupied states and two SDC4
tails in each completed pair. No lipid hydrolysis during association.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_sdc4_actn1 import tail
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidPairing(Component):
    source = (
        "R-HSA-2731147 PMID 9582338 NMR and circular dichroism "
        "support PIP2-associated tail dimers. Select one effective "
        "lipid per dimer, sequential capture and reverse release. "
        "Assume occupied tails unavailable for free ACTN1 docking. "
        "Borrow 1/(U T) recruitment and 4 T residence from SDC4:ACTN1."
    )
    tail: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=bind * tail * lipid, per_cycle=[move(1, lipid, single), spend(1, tail)])
    leave = cycle(rate=off * single, per_cycle=[move(1, single, lipid), form(1, tail)])
    join = cycle(rate=bind * single * tail, per_cycle=[move(1, single, pair), spend(1, tail)],
                 publish_extent=True)
    separate = cycle(rate=off * pair, per_cycle=[move(1, pair, single), form(1, tail)])


single = cell.stock(cytosol, "sdc4_pip2", U)
pair = cell.stock(cytosol, "sdc4_dimer_pip2", U)
parts: tuple[Component, ...] = (
    Access(pool=single).named("sdc4_pip2_access"),
    LipidPairing(tail=tail, lipid=pip2, single=single, pair=pair),
)
start: dict[Stock, Quantity] = {single: 0 * U, pair: 0 * U}
