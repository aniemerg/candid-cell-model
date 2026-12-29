"""R-HSA-450592. PMID 25588078 finds KSRP counteracts stabilization
of FOS reporters in proliferative contexts. Transfer the ARE interaction
to the existing FOS input and assume the PARN branch of PMID 15175153.
Use the shared unmodified KHSRP pool and its reversible capture rates.
Bound templates pause new starts and compete with AUF1 and ZFP36L1.

Use 250 A from FOS nuclear tailing and the assumed 12 A endpoint of
l04_pan2. Each shortening returns 238 AMP with water buffered. Count
one message through binding and inactivation, one KHSRP through release.
Compare FOS shortening and myogenic capture at matched KHSRP with
and without an incoming FOS pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_brf1_binding as fos, l04_ksrp as k, l05_dtd1 as products
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FosShortening(Component):
    source = "Borrow the assumed one T per unit PARN from myogenic ARE shortening."
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    parn: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    removal = parameter(1 / (U * T), nonnegative=True)
    shorten = cycle(
        rate=removal * bound * parn,
        per_cycle=[spend(1, bound), form(1, inactive), form(1, factor), form(238, amp)],
        publish_extent=True,
    )


bound = cell.stock(cytosol, "khsrp_fos_message", U)
inactive = cell.stock(cytosol, "fos_shortened_a12", U)
parts: tuple[Component, ...] = (
    k.KSRPCapture(cap=fos.message, partner=k.factor, occupied=bound).named("fos_khsrp_binding"),
    k.cap.CapAccess(cap=bound).named("fos_khsrp_access"),
    FosShortening(bound=bound, factor=k.factor, parn=k.parn, inactive=inactive, amp=products.amp),
)
start: dict[Stock, Quantity] = {bound: 0 * U, inactive: 0 * U}
