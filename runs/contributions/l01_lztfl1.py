"""Retain newly assembled coats before IFTAP-dependent admission.

At matched BBS7, BBS2 and BBS9 inputs compare Rabin8 engagement
and ARL6-dependent exit with and without LZTFL1. Include held coats
in BBS2 balance and count free plus held inhibitor. Pre-existing
gate-ready and recycled cohorts have already passed this step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_bbsome import assembled
from runs.contributions.l11_nphp5 import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatRetention(Component):
    source = (
        "R-HSA-5624129 and PMC3207910, LZTFL1 association and altered "
        "ciliary BBSome localization in human RPE1 cells. Approximate "
        "negative regulation as reversible cytosolic capture before "
        "first gate arrival. Assume 1:1 binding in a stable cohort, "
        "1 T capture and approach at unit inputs, 2 T residence and "
        "proportional access up to twice the approach rate."
    )
    coat: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(coat, capacity=ceiling * coat, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    approach = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * coat * inhibitor,
                 per_cycle=[spend(1, coat), spend(1, inhibitor), form(1, held)])
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, coat), form(1, inhibitor)])
    arrive = flow(source=coat, target=basal, rate=approach * coat, publish_total=True)


free = cell.stock(cytosol, "free_lztfl1", U)
held = cell.stock(cytosol, "lztfl1_bbsome", U)
route = CoatRetention(coat=assembled, inhibitor=free, held=held, basal=waiting)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
