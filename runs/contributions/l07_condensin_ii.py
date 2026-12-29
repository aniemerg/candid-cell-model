"""SETD8 products can recruit condensin II during a mitotic pulse.

R-HSA-2301205. Keep the existing free and RIZ1-bound SETD8
reaction and its SAM cost. PMID 20622854 shows NCAPD3 and NCAPG2
recognition and mitotic HeLa chromatin overlap. Model one effective
H4K20me1 contact per preassembled SMC2/SMC4/NCAPH2/NCAPD3/NCAPG2
complex. This optional contact need not explain all loading. No
motor activity or global compaction is inferred from recognition.

At mitotic=1 and equal exposed K20me0, vary SETD8 versus PHF8
release. Each occupied tail is unavailable for KMT5B or L3MBTL1.
Count one mono mark here and two in each L3MBTL1 bridge. Return
the intact mark on dissociation. Closed nuclear cohort for one
short interval with assembly and subunit turnover unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_mis18 import renewal
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CondensinContact(Component):
    source = "Borrow L3MBTL1 unit-input association time 1 T and 2 T residence for a single contact."
    free: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=renewal.mitotic * on * free * tail,
                 per_cycle=[spend(1, free), spend(1, tail), form(1, held)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[spend(1, held), form(1, free), form(1, tail)])


free = cell.stock(nucleus, "condensin_ii", U)
held = cell.stock(nucleus, "condensin_ii_h4k20me1", U)
start: dict[Stock, Quantity] = {free: 0.5 * U, held: 0 * U}  # Match initial L3MBTL1 for competition.
# Two pools here are shared. The dock below and the RB1 contact in
# l05b_rb1_condensin both spend the free cohort, and release below and
# the CDK1 mark on NCAPD3 in l06b_ncapd3_cdk1 (R-HSA-2294600, PMID
# 21498573, which licenses PLK1 and holds the complex on the mark) both
# spend the docked one. Each therefore carries one shared ceiling,
# declared with its stock, and no import of either module is added here.
parts: tuple[Component, ...] = (
    CondensinContact(free=free, tail=h4k20me1, held=held),
    Access(pool=free).named("condensin_ii_free_access"),
    Access(pool=held).named("condensin_ii_docked_access"),
)
