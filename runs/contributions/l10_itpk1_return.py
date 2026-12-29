"""MAR06575 RHEA:12455. Extend the forward pulse of l10_itpk1.
With equal IP5 compare IPPK and ATP recovery at low and high Ins134P3.
Count ATP held on ITPK1 with free adenylates and its sites with active
kinase. Transfer between rings returns ADP and never generates free Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_itpk1 import five, four, itpk1
from runs.contributions.l10_itpk1_branch import three, other
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ItpkPhosphateReturn(Component):
    source = (
        "Q13572 PMC2244811 Fig 1 human labeled phosphate transfer to "
        "ADP and subsequent capture by Ins134P3. Assume retained ATP "
        "release 1/T, unloaded-site turnover only and low occupancy. "
        "Borrow l10_itpk1 forward coefficient in reverse, implying "
        "unit equilibrium quotient without capture. Borrow 80% position "
        "6 branch and 1/T total capture at unit Ins134P3."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    at_five: Stock = reads_amount(U)
    at_six: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=reverse * free * five * adp,
                 per_cycle=[move(1, five, four), move(1, free, bound), spend(1, adp)],
                 publish_extent=True)
    exchange = cycle(rate=release * bound,
                     per_cycle=[move(1, bound, free), form(1, atp)], publish_extent=True)
    five_transfer = cycle(rate=0.2 * capture * bound * three,
                          per_cycle=[move(1, bound, free), move(1, three, at_five), form(1, adp)],
                          publish_extent=True)
    six_transfer = cycle(rate=0.8 * capture * bound * three,
                         per_cycle=[move(1, bound, free), move(1, three, at_six), form(1, adp)],
                         publish_extent=True)


bound = cell.stock(cytosol, "itpk1_retained_atp", U)
route = ItpkPhosphateReturn(free=itpk1, bound=bound, five=five, four=four, three=three,
                            at_five=ip4, at_six=other, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route, Access(pool=itpk1).named("free_itpk1_access"),
    Access(pool=bound).named("itpk1_atp_access"), Access(pool=five).named("inositol_13456_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
