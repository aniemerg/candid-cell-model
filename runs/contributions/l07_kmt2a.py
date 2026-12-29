"""Two successive K4 transfers on the same cohort of H3 tails as K27.

CPX-5850 Description and Complex properties motivate the assembled enzyme.
Human five-component MLL1 core reconstitution (JBC 2009, PII
S0021925819547937) accumulated a mono intermediate before dimethylation.
Model separate encounters, stopping at me2 for this preparation. No claim
that me3 is absent in cells. Each event spends one SAM and releases SAH.
Access scales both requests using the shared open fraction without spending
the chromatin signal. Ignore erasure within this short cohort.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import accessibility as ac
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class K4Transfer(Component):
    source = (
        "CPX-5850. Equal effective rates for both transfers borrow the "
        "CREBBP scale at 1 U SAM and full access. No absolute calibration."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * ac.recruitable.of(substrate, opened, closed),
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


class SAMAccess(Component):
    source = "Assume proportional access with a turnover ceiling of two pools per T."
    donor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)


kmt2a = cell.stock(nucleus, "active_kmt2a_complex", U)
me0 = cell.stock(nucleus, "h3k4_me0", U)
me1 = cell.stock(nucleus, "h3k4_me1", U)
me2 = cell.stock(nucleus, "h3k4_me2", U)
sam = cell.stock(nucleus, "nuclear_sam", U)
sah = cell.stock(nucleus, "nuclear_sah", U)
# Four methyl equivalents cover one transfer per site on average.
start: dict[Stock, Quantity] = {
    kmt2a: 1 * U, me0: 4 * U, me1: 0 * U, me2: 0 * U, sam: 4 * U, sah: 0 * U,
}


def step(before: Stock, after: Stock) -> K4Transfer:
    return K4Transfer(
        enzyme=kmt2a, substrate=before, product=after, donor=sam, spent=sah,
        opened=ac.opened, closed=ac.closed,
    ).named("write_" + after.key.replace(".", "_"))


mono = step(me0, me1)
di = step(me1, me2)
parts: tuple[Component, ...] = (
    synthesis(kmt2a, 0.05 * U / T, source="Assume assembly balances loss at 1 U."),
    degradation(kmt2a, 0.05 / T, source="Borrow SAGA's illustrative 20 T lifetime."),
    mono, di, SAMAccess(donor=sam),
)
