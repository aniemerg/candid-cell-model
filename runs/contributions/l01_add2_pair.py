"""PMID 7642559 describes adducin heterodimers and tetramers.
Resolve CPX-2638 from individual chains before ROCK2 marking or
spectrin-actin capping. Use the existing ADD1 handle as the mobile
alpha input in this membrane-skeleton scenario. Leave ADD3 absent
for the alpha-beta-only comparison. PMID 10845937 mouse erythrocyte
data motivate testing alternative gamma availability in a coexpressing
cohort without transferring expression ratios to human cells.

Vary beta at fixed alpha in place of preloaded CPX-2638. Compare
junction occupancy and ACTB release. Count one of each in a pair,
two of each in any derived tetramer including marked and bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_add3 import AdducinPair, alpha
from runs.contributions.l12_adducin import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaBetaPair(AdducinPair):
    source = "Assume the same 1/(U T) capture and 0.5/T escape as ADD1:ADD3."


class AdducinTetramer(Component):
    source = (
        "Borrow ADD1:ADD3 unordered encounter rate and assume stable "
        "tetramers through the capping pulse. No mixed beta-gamma units."
    )
    pair: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * pair * pair / 2,
                 per_cycle=[spend(2, pair), form(1, tetramer)], publish_extent=True)


beta = cell.stock(cytosol, "mobile_add2", U)
pair = cell.stock(cytosol, "add1_add2_pair", U)
parts: tuple[Component, ...] = (
    AlphaBetaPair(receptor=alpha, sites=beta, occupied=pair).named("add2_pair_alphabetapair"),
    Access(pool=alpha).named("mobile_add1_access"),
    Access(pool=pair).named("add1_add2_pair_access"),
    AdducinTetramer(pair=pair, tetramer=available),
)
start: dict[Stock, Quantity] = {beta: 0 * U, pair: 0 * U}
