"""MAR03276 RHEA:40862. Follow the explicit 9Z C16 structure
(n-7) despite the pathway title. At equal input compare 2E,9Z
retention and 7Z C14 production across local oxygen availability.
Count each ACOX1 chain across both redox forms and TYSND1 states.
Only flavin recovery consumes oxygen and produces peroxide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l06_c26 as ref
from runs.contributions.l06_adipoyl import DicarboxylateSplit
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class BoundFlavin(Component):
    source = (
        "Q15067. Represent MAR03276 reversibility on enzyme-bound FAD "
        "before O2 reoxidation. Reverse 0.1/(U T) is a sensitivity "
        "assumption, not measured net reductase activity. Choose "
        "unit encounter and twice faster reoxidation at unit pools. "
        "Assume only resting enzyme accesses processing and loss."
    )
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    forward = parameter(1/(U*T), nonnegative=True)
    reverse = parameter(0.1/(U*T), nonnegative=True)
    recover = parameter(2/(U*T), nonnegative=True)
    transfer = cycle(rate=forward * oxidized * ester,
                     per_cycle=[move(1, oxidized, reduced), move(1, ester, trans)])
    back = cycle(rate=reverse * reduced * trans,
                 per_cycle=[move(1, reduced, oxidized), move(1, trans, ester)])
    reset = cycle(rate=recover * reduced * gas,
                  per_cycle=[move(1, reduced, oxidized), move(1, gas, peroxide)], publish_extent=True)


class MonoeneSplit(DicarboxylateSplit):
    source = "Borrow l06_c26 1/(U² T) ACAA1 cleavage with a distal cis bond."


px = ref.px
c16, trans, hydroxy, keto, c14, full_red, cut_red = stocks = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "palmitoleoyl_coa", "trans2_cis9_c16_coa", "3r_hydroxy_cis9_c16_coa",
        "3_oxo_cis9_c16_coa", "cis_7_tetradecenoyl_coa", "reduced_acox1", "reduced_acox1_bc",
    )
)
parts: tuple[Component, ...] = (
    *(BoundFlavin(oxidized=o, reduced=r, ester=c16, trans=trans, gas=px.oxygen,
                  peroxide=px.peroxide).named(label) for o, r, label in (
        (px.acox1, full_red, "n7_full_acox1"), (px.processed, cut_red, "n7_cut_acox1"),
    )),
    ref.StraightChainHydration(full=ref.dbp.active, hydratase=ref.hyd, dehydrogenase=ref.dh,
                               enoyl=trans, hydroxy=hydroxy, keto=keto,
                               nad=ref.dbp.nad, nadh=ref.dbp.nadh).named("px_n7_c16_middle"),
    MonoeneSplit(enzyme=px.acaa1, keto=keto, free=px.coa, c2=px.acetyl, shorter=c14),
    *(Access(pool=s).named(label) for s, label in (
        (px.processed, "acox1_bc_access"), (c16, "px_palmitoleoyl_access"),
        (trans, "px_2e_9z_c16_access"), (full_red, "reduced_acox1_access"),
        (cut_red, "reduced_acox1_bc_access"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
