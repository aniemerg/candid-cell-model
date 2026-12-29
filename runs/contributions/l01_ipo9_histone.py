"""Cargo-specific Ran handoff for newly synthesized canonical H2A.

Q96P70, PMID 30855230 supports IPO9 shielding H2A-H2B and retention
of the dimer on RanGTP binding before chromatin deposition. Supply
only the H2B partner. Reuse SLBP-dependent H2A and a single ANP32E
vacancy per transferred dimer. Assume a compatible chromatin acceptor.
Hepatocyte total ~82300 IPO9 copies/cell (PMID 35579278) does not
define idle carrier availability in this S-phase pulse.

Vary H2B at matched S7 and follow S7 import and canonical refill.
Both transport states hold one carrier and a dimer, nuclear additionally
holds one Ran-GTP until handoff. Existing IPO9 return hydrolyzes it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_h2a_slbp import protein
from runs.contributions.l05_ipo9 import carrier, returning
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l07_h2az_return import gap
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus, h2a


class HistoneTransit(Component):
    source = (
        "Assume coupled dimer loading at unit partners in 1 T, 2 T "
        "abort interval, rapid nuclear entry with Ran capture and "
        "HIRIP3-like unit transfer. No extra ATP or free histone pool."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    load = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=load * a * b * free,
                     per_cycle=[move(1, free, loaded), spend(1, a), spend(1, b)])
    abort = cycle(rate=off * loaded, per_cycle=[move(1, loaded, free), form(1, a), form(1, b)])
    enter = cycle(rate=encounter * loaded * ran, per_cycle=[move(1, loaded, ready), spend(1, ran)])
    deposit = cycle(rate=encounter * ready * gap,
                    per_cycle=[move(1, ready, returning), move(1, gap, restored)], publish_extent=True)


b = cell.stock(cytosol, "new_soluble_canonical_h2b", U)
loaded = cell.stock(cytosol, "ipo9_h2a_h2b", U)
ready = cell.stock(nucleus, "ipo9_ran_gtp_h2a_h2b", U)
parts: tuple[Component, ...] = (
    Access(pool=protein).named("soluble_h2a_access"),
    Access(pool=loaded).named("ipo9_histone_access"),
    HistoneTransit(a=protein, b=b, free=carrier, loaded=loaded, ran=ran_gtp,
                   ready=ready, gap=gap, restored=h2a, returning=returning),
)
start: dict[Stock, Quantity] = {b: 0 * U, loaded: 0 * U, ready: 0 * U}
