"""MAR04501, P29401. TKT and TALDO1 can now convert two X5P and
one R5P to one GAP and two F6P, conserving 15 carbons and three
phosphates. Reverse demand competes with GAPDH and PFK. Count one
thiamine diphosphate per loaded site in the thiamine balance. An
initial holo pulse permits exchange before TPK1 supplies new cofactor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_rpel1 import xylulose
from runs.contributions.l05_adprm import r5p
from runs.contributions.l06_tpk1 import tpp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fbp2 import f6p, gap
from runs.contributions.l10_shpk import e4p, s7p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Transketolase(Component):
    source = (
        "PMID 20667822, human TKT. Buffer Mg, assume mature dimers with "
        "one ThDP per site, loading 1/(U T) and protective binding for "
        "10 T. Borrow isolated ratios R5P X5P/(S7P GAP) = 0.48 and "
        "F6P GAP/(E4P X5P) = 29.7 from rat liver study PMID 3079759. "
        "Assume equal 1 U occupancy scales and 1/T limiting turnover."
    )
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    x: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    pentose_ratio = parameter(0.48, nonnegative=True)
    hexose_ratio = parameter(29.7, within=(0.001, 1000))
    load = cycle(rate=loading * apo * cofactor,
                 per_cycle=[spend(1, apo), spend(1, cofactor), form(1, active)])
    unload = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, apo), form(1, cofactor)])
    _common = turnover * active / ((1 * U + x + seven + six) * (1 * U + r + four + three))
    first = cycle(rate=_common * x * r,
                  per_cycle=[move(1, x, three), move(1, r, seven)], publish_extent=True)
    undo_first = cycle(rate=_common * pentose_ratio * seven * three,
                       per_cycle=[move(1, three, x), move(1, seven, r)], publish_extent=True)
    second = cycle(rate=_common * x * four,
                   per_cycle=[move(1, x, three), move(1, four, six)], publish_extent=True)
    undo_second = cycle(rate=_common * six * three / hexose_ratio,
                        per_cycle=[move(1, three, x), move(1, six, four)], publish_extent=True)


apo = cell.stock(cytosol, "apo_tkt_sites", U)
active = cell.stock(cytosol, "thdp_tkt_sites", U)
route = Transketolase(apo=apo, active=active, cofactor=tpp_c, x=xylulose, r=r5p,
                      seven=s7p, four=e4p, six=f6p, three=gap)
parts: tuple[Component, ...] = (
    route,
    *(Access(pool=s).named(f"tkt_{n}_access") for s, n in (
        (apo, "apo"), (tpp_c, "thdp"),
        (s7p, "s7p"), (e4p, "e4p"))),
    synthesis(apo, 0.05 * U / T, source="Assume site supply balances 1 U apo pool."),
    degradation(apo, 0.05 / T, source="Borrow TALDO1 lifetime after cofactor release."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, active: 1 * U}
