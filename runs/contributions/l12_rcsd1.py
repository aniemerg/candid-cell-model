"""Q6JBY9. PMID 15850461 reports CapZIP-CapZ association,
MK2 phosphorylation of human CapZIP in vitro and stress-induced
dissociation in cells. Treat Ser179 marking as a proxy for the
release response. Neither sole kinase nor site sufficiency established.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_capza1 import dimer
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l04_brf1_mk2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapZipBinding(TransContact):
    source = (
        "Assume one CapZIP per soluble CAPZA1:CAPZB, unavailable "
        "for terminal capture while held. Borrow dimer assembly "
        "1/(U T) and escape 0.5/T."
    )


class CapZipRelease(Component):
    source = (
        "Resolve only the bound substrate. Assume 1 T transfer at "
        "1 U ATP and active MK2. Keep the mark for this pulse."
    )
    kinase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=activity * kinase * occupied * atp,
                    per_cycle=[move(1, occupied, product), form(1, cap), move(1, atp, adp)],
                    publish_extent=True)


free, held, marked = (cell.stock(cytosol, name, U) for name in (
    "mobile_rcsd1", "rcsd1_capza1_capzb", "rcsd1_ps179",
))
parts: tuple[Component, ...] = (
    CapZipBinding(receptor=free, sites=dimer, occupied=held),
    Access(pool=held).named("rcsd1_capz_access"),
    # l02_rcsd1_capza2 binds the same mobile CapZIP to the CAPZA2 dimer.
    Access(pool=free).named("mobile_rcsd1_access"),
    CapZipRelease(kinase=active, occupied=held, cap=dimer, product=marked, atp=atp_c, adp=adp_c),
)
# Compare barbed-end availability across MK2 inputs at equal CapZIP.
# Held contains one of each CapZ chain. Marked retains one phosphate.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, marked: 0 * U}
