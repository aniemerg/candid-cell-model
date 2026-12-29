"""Q8TBZ3. PMID 37798301 supports LRP6 deubiquitylation
by USP46 with UAF1 and WDR20 in human cells. Use a directly
tagged LRP6 pulse separate from the Frizzled-dependent withdrawal
in l09_znrf3. Assume rapid exchange with the l09_usp46 enzyme
cohort in a coexpression scenario. Compare GluA1 rescue and
available LRP6 for DKK1. No free Ub yield assigned to tag sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp46 import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Wdr20Contact(InhibitorBinding):
    source = (
        "Assume available USP46-UAF1 receives one WDR20 before "
        "one receptor binds. Use matched 1/(U T) capture and "
        "0.5/T release. Assume permissive Wnt localization."
    )


class LrpRecovery(Component):
    source = (
        "Borrow GluA1 1 T editing at unit activity, assuming "
        "rapid surface access upon hydrolysis with buffered "
        "water and one recovered tag set per LRP6."
    )
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    edit = cycle(rate=turnover * held,
                 per_cycle=[move(1, held, receptor), form(1, enzyme), form(1, released)],
                 publish_extent=True)


pair, wdr20, tagged, bound, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "usp46_uaf1", "free_wdr20", "directly_tagged_lrp6", "usp46_wdr20_lrp6", "lrp6_tag_sets",
))
parts: tuple[Component, ...] = (
    Wdr20Contact(inhibitor=pair, partner=wdr20, bound=active).named("usp46_wdr20"),
    Wdr20Contact(inhibitor=active, partner=tagged, bound=bound).named("usp46_lrp6"),
    LrpRecovery(held=bound, enzyme=active, released=released, receptor=receptor),
    Access(pool=active).named("assembled_usp46_access"),
    Access(pool=bound).named("usp46_lrp6_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
