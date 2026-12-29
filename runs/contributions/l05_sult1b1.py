"""Human-GEM MAR06829, RHEA:67893. Select cytosolic SULT1B1
from the broad gene rule. Human preference for 3,3'-T2 is summarized
in doi:10.1089/thy.2013.0109. Restrict this optional route to T2
when T3 and reverse T3 are minor competing acceptors for SULT1B1.
DIO1 supplies T2 from reverse T3. SULT1A1 still handles T2 and T3.

At fixed DIO1 and SULT1A1 vary SULT1B1 and follow T3 delivery to
THRA and PAP clearance through BPNT1. Count two iodines per T2
or conjugate, one sulfate transferred and one PAP per turnover.
Use shared cytosolic conjugate retention and buffered protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sult1a1 import inactive, pap, paps, t2s
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class T2Transfer(Component):
    source = (
        "PMID 12773305 rat SULT1B1 apparent Km(T2) 7.7 micromolar. "
        "Assume PAPS midpoint 3 U within that study's 2 to 6.9 micromolar "
        "range across preparations. Borrow SULT1A1 1 micromolar/U and "
        "one turnover per active site per T with independent donor binding."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(7.7 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=turnover * enzyme * acceptor / (km + acceptor) * donor / (3 * U + donor),
        per_cycle=[move(1, acceptor, conjugate), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_sult1b1_sites", U)
parts: tuple[Component, ...] = (
    T2Transfer(enzyme=active, acceptor=inactive, donor=paps, spent=pap, conjugate=t2s),
    Access(pool=inactive).named("t2_33prime_access"),
    synthesis(active, 0 * U / T, source="Optional SULT1B1 pulse, replenishment initially off."),
    degradation(active, 0.1 / T, source="Borrow SULT1A1 10 T site lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
