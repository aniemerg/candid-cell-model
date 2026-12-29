"""Q8IVL6. Follow the ER complex instead of inferring proline specificity.

PMC4847768 reports association of SC65, P3H3 and LH1 and altered
collagen lysine hydroxylation in mouse tissue. Transfer that direction
conditionally. Supply preassembled P3H3:SC65 opportunities. Each bound
unit retains one existing active LH1 equivalent, protected from free
turnover. LH1 catalyzes the same lysine reaction in both states.
No independent RHEA:22872 substrate assigned to P3H3.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_plod1 import active, early, hyl
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Sc65Recruitment(Component):
    source = (
        "Assume 1 T association at unit LH1, 2 T residence, and twice "
        "the free effective activity through local substrate presentation. "
        "Borrow LH1 1 U 2-oxoglutarate half scale and rapid gas exchange. "
        "The unassisted folding bypass remains with l02_plod1."
    )
    scaffold: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    enzymes = share(free, capacity=limit * free, grant=proportional)
    sites = share(substrate, capacity=limit * substrate, grant=proportional)
    bind = cycle(rate=capture * free * scaffold,
                 per_cycle=[move(1, free, held), spend(1, scaffold)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, free), form(1, scaffold)])
    hydroxylate = cycle(
        rate=activity * held * substrate * oxygen * keto / (keto + 1 * U),
        per_cycle=[move(1, substrate, product), move(1, keto, acid),
                   spend(1, oxygen), form(1, gas)],
        publish_extent=True,
    )


scaffold = cell.stock(cytosol, "er_p3h3_sc65", U)
bound = cell.stock(cytosol, "er_p3h3_sc65_lh1", U)
parts: tuple[Component, ...] = (
    Sc65Recruitment(scaffold=scaffold, free=active, held=bound, substrate=early,
                    product=hyl, oxygen=oxygen, keto=keto, acid=succinate, gas=gas),
    # l02_p3h4 pairs and separates the scaffold, so LH1 capture is no
    # longer its only draw.
    Access(pool=scaffold).named("er_p3h3_sc65_access"),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, bound: 0 * U}
