"""At matched surface delivery vary CTNNA1 monomer and compare
JUP-dependent shedding, beta-catenin contact formation and CTNNA1
homodimers. Each occupied tail retains one CDH1, JUP and CTNNA1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_procdh1 import alternative
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ctnna1 import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlakoglobinContact(Component):
    source = (
        "Reactome 99 R-HSA-9817330 PMIDs 9700170 and 21937720. "
        "Select JUP alternative on mature surface tail. Borrow "
        "l01_cdh1_actin CTNNB1 branch 0.3/(U T) capture and 0.3/T "
        "release for comparison only. Assume dissociation before MMP7 "
        "access, with no force-dependent state assigned to JUP."
    )
    tail: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(0.3 / (U*T), nonnegative=True)
    off = parameter(0.3 / T, nonnegative=True)
    dock = cycle(rate=bind * tail * alpha, per_cycle=[move(1, tail, occupied), spend(1, alpha)],
                 publish_extent=True)
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, tail), form(1, alpha)])


occupied = cell.stock(cytosol, "surface_cdh1_jup_ctnna1", U)
parts: tuple[Component, ...] = (
    Access(pool=alternative).named("surface_cdh1_jup_access"),
    PlakoglobinContact(tail=alternative, alpha=single, occupied=occupied),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
