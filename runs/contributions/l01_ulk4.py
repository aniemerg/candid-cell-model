"""Optional Hedgehog-responsive ciliary pulse after STK36 activation.

Vary ULK4 with matched GLI2 and GLI3. Follow CBP-bound GLI3 and
GLI1 production while STK36 is engaged at the tip. Count one active
kinase and one adaptor in either complex. The ternary also holds
one unmarked GLI2. Stop at the first GLI2 phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_stk36 import active
from runs.nuclear_inventory import cell


class TipSelection(SkaPairing):
    source = (
        "Q96C45 PMID 38096226 Ulk4 bridges Stk36 and Gli2 at ciliary "
        "tips. Assume capture within the cilium, kinase first, and "
        "restricted GLI3 access during residence. Borrow GLI3:CBP "
        "1/(U T) encounter and 0.5/T release. No ULK4 kinase activity."
    )


class TipTransfer(Component):
    source = (
        "PMID 38096226. Assume one effective STK36 transfer with rapid "
        "cytosolic nucleotide access, 1/(U T) after substrate capture "
        "matching the GLI3 unit-input scale. Retain tip kinase."
    )
    ternary: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(rate=activity * ternary * atp,
                   per_cycle=[move(1, ternary, scaffold), form(1, product), move(1, atp, adp)],
                   publish_extent=True)


adaptor, binary, gli2, ternary, marked = states = tuple(cell.stock(cilium, name, U) for name in
    ("ulk4", "ulk4_stk36", "full_length_gli2", "ulk4_stk36_gli2", "phospho_gli2"))
parts: tuple[Component, ...] = (
    TipSelection(first=adaptor, second=active, pair=binary).named("ulk4_kinase"),
    TipSelection(first=binary, second=gli2, pair=ternary).named("ulk4_substrate"),
    TipTransfer(ternary=ternary, scaffold=binary, product=marked, atp=atp_c, adp=adp_c),
    Access(pool=active).named("ciliary_stk36_access"),
    Access(pool=binary).named("ulk4_stk36_access"),
    Access(pool=ternary).named("ulk4_stk36_gli2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
