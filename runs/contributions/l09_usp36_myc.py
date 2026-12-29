"""Q9P275. PMC4378440 reports MYC rescue by nucleolar USP36.
Compare fibrillarin rescue during an overlapping MYC pulse. Count
held in both totals. Rescued MYC retains its unresolved phosphates
because several ligases and phosphoforms feed the shared tagged pool.
Stop before re-export. No conversion of 6170 hepatocyte copies
(PMID 35579278 row 9731) to an active fraction or second supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_usp36 import enzyme
from runs.contributions.l09_b56a import tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.nuclear_inventory import cell, nucleus


class MycRecovery(Usp21Hydrolysis):
    source = (
        "Borrow USP21 1/T hydrolysis with buffered water. Release "
        "one uncharged chain equivalent matching the unresolved "
        "POLR1A package. Keep it separate from activated donors."
    )


class MycContact(Usp21Capture):
    source = (
        "Assume 1 in 10 tagged molecules transiently samples the "
        "nucleolus, irrespective of ligase. Scale the fibrillarin "
        "encounter to 0.1/(U T), assume USP21 off rate 0.5/T."
    )


held, rescued, chain = states = tuple(cell.stock(nucleus, name, U) for name in (
    "usp36_tagged_myc", "nucleolar_rescued_myc", "usp36_myc_chain_equivalents",
))
parts: tuple[Component, ...] = (
    MycContact(inhibitor=enzyme, partner=tagged, bound=held, association=0.1 / (U * T)),
    MycRecovery(occupied=held, enzyme=enzyme, site=rescued, returned=chain),
    Access(pool=enzyme).named("nucleolar_usp36_access"),
    Access(pool=tagged).named("tagged_myc_access"),
    Access(pool=held).named("usp36_myc_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
