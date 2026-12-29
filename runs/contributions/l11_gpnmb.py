"""Vary a mature surface cohort at fixed ADAM10. Compare CDH2
shedding via TSPAN15. Count occupied enzyme once in both totals.
Follow the external and membrane portions as separate balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GpnmbRelease(Component):
    source = (
        "Q14956 PMID 20711474 ADAM10-dependent release in cultured "
        "human breast cell lines. Extrapolate cleavage alone to an "
        "optional normal surface pulse. Do not infer that the shed "
        "fragment retains the syndecan contact reported for membrane "
        "protein. Borrow PCDH12 effective encounter, 0.5/T escape and "
        "1/T cut. Assume water buffered, occupied protease protected, "
        "surface ADAM10 supply and free turnover as in l05_mir449."
    )
    surface: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    exterior: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * surface * enzyme,
                 per_cycle=[move(1, surface, bound), spend(1, enzyme)])
    detach = cycle(rate=escape * bound, per_cycle=[move(1, bound, surface), form(1, enzyme)])
    shed = cycle(rate=cleavage * bound,
                 per_cycle=[move(1, bound, fragment), form(1, enzyme), form(1, exterior)],
                 publish_extent=True)


surface, bound, stub, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_gpnmb", "adam10_gpnmb", "surface_gpnmb_stub", "outside_gpnmb_ectodomain",
))
parts: tuple[Component, ...] = (
    GpnmbRelease(surface=surface, enzyme=adam10, bound=bound, fragment=stub, exterior=released),
    Access(pool=bound).named("gpnmb_cleavage_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
