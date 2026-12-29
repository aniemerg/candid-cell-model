"""Q3B820. PMC7021493, human-cell localization and recruitment
experiments support an inner scaffold involving FAM161A, POC1B,
POC5 and centrin-2. Use the centrin-bound tetramer convention of
l01_poc5 and keep the interphase augmin route downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_poc5 import scaffold
from runs.contributions.l08_ccdc15 import built
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerRecruitment(Component):
    source = (
        "Use incorporated POC1B as a proxy for the amount of competent "
        "wall in this added cohort. Assume excess wall contacts, 1 U "
        "midpoint and 2 T residence before POC5 capture. Assume one "
        "FAM161A unit per stable tetramer contact at the l01_poc5 "
        "unit encounter rate. No obligatory subunit ratio inferred."
    )
    wall: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=arrival * mobile * wall / (1 * U + wall),
                 per_cycle=[move(1, mobile, localized)])
    leave = cycle(rate=off * localized, per_cycle=[move(1, localized, mobile)])
    recruit = cycle(rate=bind * localized * tetramer,
                    per_cycle=[move(1, tetramer, resident), spend(1, localized)], publish_extent=True)


mobile, localized, tetramer = (
    cell.stock(cytosol, name, U) for name in (
        "free_fam161a", "centriolar_fam161a", "mobile_poc5_centrin_tetramer",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=localized).named("centriolar_fam161a_access"),
    InnerRecruitment(wall=built, mobile=mobile, localized=localized,
                     tetramer=tetramer, resident=scaffold),
)
# Supply mobile tetramers instead of resident ones and follow luminal
# gamma retention. Count one FAM161A in every new resident state.
start: dict[Stock, Quantity] = {mobile: 0 * U, localized: 0 * U, tetramer: 0 * U}
