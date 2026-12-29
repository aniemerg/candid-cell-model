"""R-HSA-1564142. Compete for newly secreted collagen IV alpha112.

PMC2242443 compares human placental collagen IV with a native
murine preparation at 37 C. Lower turnover on native material
argues against treating the intact trimer as gelatin. Select the
alpha1/alpha2-containing cohort before NC1 association. Ignore
attack on networked or other chain compositions. A cleaved set
is no longer available for intact junctions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col4a1 import secreted
from runs.contributions.l02_mmp15 import active
from runs.contributions.l03_collagen_iv import collagen


class BasementCollagenTurnover(Component):
    source = (
        "Borrow 1 T unit capture from MMP1, 2 T reversible dwell "
        "without cutting. Set effective commitment to 0.1/T, one "
        "tenth the unit gelatin hazard, illustrative since secreted "
        "protomers differ from both preparations. Ignore cleavage "
        "pattern, buffer water. Allow unit binding and free turnover."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, substrate), form(1, enzyme)])
    process = cycle(rate=turnover * held,
                    per_cycle=[move(1, held, product), form(1, enzyme)], publish_extent=True)


class GelatinaseAccess(Component):
    source = "Share MMP2 between substrate binding and free enzyme turnover."
    enzyme: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    available = share(enzyme, capacity=limit * enzyme, grant=proportional)


bound = collagen("mmp2_bound_112")
fragments = collagen("fragments_112")
route = BasementCollagenTurnover(enzyme=active, substrate=secreted, held=bound, product=fragments)
parts: tuple[Component, ...] = (GelatinaseAccess(enzyme=active), route)
# Vary MMP15-dependent gelatinase supply at matched 112 and 556
# secretion. Compare mixed NC1 pairs and type I gelatin digestion.
# Bound counts one MMP2. Each new state holds two alpha1 and one
# alpha2 equivalent even after loss of junction eligibility.
start: dict[Stock, Quantity] = {bound: 0 * U, fragments: 0 * U}
