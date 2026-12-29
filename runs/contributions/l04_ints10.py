"""Q9NVR2. doi:10.1038/s41467-020-17232-2 Fig 4 reports U1
stem-loop binding and cleavage-module association of the human
INTS10:13:14 complex. Model one optional facilitated U1 handoff.
No sequence specificity or absolute requirement inferred. Assume
brief occupancy preserves eligibility until dissociation or capture.
An RNA handed off enters the same engaged pool as direct recognition.
Both the existing cleavage module and backbone must be available.

Compare 0 and 1 U INTS10 with matched INTS13:14, pre-U1 and pre-U2
for U1 readthrough and U2 competition. Count bound in the U1 and
trimer totals. Existing cleavage and PHAX transfer are unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ints11 as base
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class U1Presentation(Component):
    source = "Borrow direct 1 T capture at unit partners and assume immediate trimer release."
    bound: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    shoulder: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    present = cycle(
        rate=transfer * bound * shoulder * enzyme,
        per_cycle=[spend(1, shoulder), spend(1, enzyme), move(1, bound, engaged), form(1, trimer)],
        publish_extent=True,
    )


ints10, pair, trimer, bound = (
    cell.stock(nucleus, name, U) for name in
    ("available_ints10", "ints13_ints14", "ints10_13_14", "ints10_13_14_u1")
)
# Borrow reversible capture at 2/(U T) and 2 T residence from CapPartner.
parts: tuple[Component, ...] = (
    CapPartner(cap=pair, partner=ints10, occupied=trimer).named("ints10_join"),
    CapPartner(cap=base.u1, partner=trimer, occupied=bound).named("ints10_u1_capture"),
    Access(pool=trimer).named("ints10_trimer_access"),
    Access(pool=bound).named("ints10_u1_access"),
    U1Presentation(bound=bound, trimer=trimer, shoulder=base.shoulder,
                   enzyme=base.assembly.active, engaged=base.first),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ints10, pair, trimer, bound)}


# PMID 32647223. The INTS13:14 heterodimer precedes INTS10
# recruitment. Vary free INTS14 instead of supplying a preformed
# pair. Count one copy of each in pair, trimer and U1-bound states.
# Assume a stable submodule over the capture window with a longer
# residence (10 T) than the reversible INTS10 contact (2 T).
ints13 = cell.stock(nucleus, "free_ints13", U)
ints14 = cell.stock(nucleus, "free_ints14", U)
parts += (
    Access(pool=pair).named("ints13_14_access"),
    CapPartner(cap=ints13, partner=ints14, occupied=pair,
               dissociation=0.1 / T).named("ints13_14_assembly"),
)
start.update({ints13: 0 * U, ints14: 0 * U})
