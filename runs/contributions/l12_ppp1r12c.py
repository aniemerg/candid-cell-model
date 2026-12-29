"""PMID 22137581 supports direct AMPK phosphorylation of PPP1R12C
at Ser452 and phosphorylation-dependent 14-3-3 zeta association.
Use the existing alpha2 heterotrimer as a conditional catalytic source,
without inferring beta/gamma specificity or a direct effect on PP1.
Assume one mobile YWHAZ binding unit per marked substrate.

As in l04_ksrp_akt, assume rapid redistribution of free YWHAZ.
Lump exit from the available nuclear reservoir with cytosolic capture
and return with dissociation. No nuclear PPP1R12C implied. Compare
FOXO3 export at fixed YWHAZ with and without the substrate pulse.
Add occupied to shared YWHAZ balance. Free plus bound pSer452 gains
one site per ATP consumed. No turnover or dephosphorylation in pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l10_alpha2 import active
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyosinRegulator(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Illustrative 1/T phosphorylation at unit substrates, matching
    # FOXO3 capture and return scales. Buffer protons.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=activity * kinase * free * atp,
                   per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    bind = cycle(rate=capture * marked * adapter,
                 per_cycle=[move(1, marked, occupied), spend(1, adapter)], publish_extent=True)
    detach = cycle(rate=release * occupied, per_cycle=[move(1, occupied, marked), form(1, adapter)])


free, marked, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "ppp1r12c", "ppp1r12c_ps452", "ppp1r12c_ps452_ywhaz",
    )
)
parts: tuple[Component, ...] = (
    MyosinRegulator(kinase=active, free=free, marked=marked, adapter=ywhaz, occupied=occupied, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, occupied)}
