"""Optional ATP-driven opening of a CHD7-responsive enhancer subset.

Q9P2D1 isoform 1, RHEA:13065. PMID 28533432 reports sliding by
purified CHD7 with linker-dependent behavior. UniProt lists 6.4 nM
for ATP. Do not map that annotation to ATP stock or a rate for net
opening. Mouse granule precursors (doi:10.1038/s41467-021-25846-3)
motivate an opening-biased subset. Sliding can have either sign.
Use K4me1 as an enhancer abundance proxy, without consuming the mark
or requiring direct recognition. No inference of a human target gene.

Compare active developmental CHD7 with absent input at equal K4me1.
Each effective transition retains total chromatin and transfers one
ATP to ADP and phosphate as in nBAF. Open chromatin changes the
recruitable fraction used by KMT2A and promoter occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions.l07_kmt2a import me1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnhancerSliding(Component):
    source = (
        "PMID 28533432. Assume 1 U ATP half-response under rapid exchange. "
        "At 1 U ATP match nBAF 0.4/(U T) before eligibility. Map one "
        "K4me1 per four reference H3 units to 25% eligible chromatin."
    )
    motor: Stock = reads_amount(U)
    enhancer: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.8 / (U * T), nonnegative=True)
    slide = cycle(
        rate=activity * motor * closed * (enhancer / (4 * U)) * (atp / (1 * U + atp)),
        per_cycle=[move(1, closed, opened), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


motor = cell.stock(nucleus, "active_chd7_isoform1", U)
parts: tuple[Component, ...] = (
    synthesis(motor, 0 * U / T, source="Optional precursor context, 0.05 U/T sustains 1 U."),
    degradation(motor, 0.05 / T, source="Borrow GBAF mean 20 T lifetime."),
    EnhancerSliding(motor=motor, enhancer=me1, closed=ac.closed, opened=ac.opened,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {motor: 0 * U}
