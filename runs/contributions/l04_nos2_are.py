"""PMID 16126846, human RNA stability assays. KSRP and HuR
compete for a NOS2 3' UTR element. Use one accessible site per
optional host RNA. Limit this comparison to RNA stability without
protein production or signaling. Assume the PARN arm of KHSRP
recruitment (PMID 15175153) and the illustrative FOS tail, A250
to A12. HuR occupation protects the site until dissociation.
Compare matched long RNA with variable cytosolic HuR for FOS
access to PARN and remaining long NOS2 RNA. Count one transcript
per occupied or committed state. Return both KHSRP and PARN on
shortening with 238 AMP, retaining the remaining tail.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_ksrp_fos as are, l06_elavl1 as stabilizer
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message, protected, bound, committed, short = states = tuple(
    cell.stock(cytosol, "nos2_are_" + key, U)
    for key in ("message", "hur", "khsrp", "khsrp_parn", "a12")
)
parts: tuple[Component, ...] = (
    Access(pool=message).named("nos2_are_access"),
    are.k.cap.CapAccess(cap=bound).named("nos2_khsrp_access"),
    # Borrow HuR 1 T residence from MYC and FOS KHSRP binding unchanged.
    CapPartner(cap=message, partner=stabilizer.hur, occupied=protected,
               association=1 / (U * T), dissociation=1 / T).named("nos2_hur"),
    are.k.KSRPCapture(cap=message, partner=are.k.factor, occupied=bound).named("nos2_khsrp"),
    are.FosShortening(bound=bound, committed=committed, factor=are.k.factor,
                      parn=are.k.parn, inactive=short, amp=are.products.amp).named("nos2_tail_loss"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
