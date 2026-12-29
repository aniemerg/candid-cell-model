"""P25685. PMID 32490574 reconstituted Hsc70 and DNAJB1 disassemble
HSF1 trimers. Follow a compatible pulse from l09_hsf1. Lump nuclear
entry and DNA association. No transcriptional output assigned. Return
three monomers to resting sensor capacity after rapid nuclear exit.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l08_hikeshi import retained
from runs.contributions.l09_hsf1 import factor, released
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class HsfRecovery(Component):
    source = (
        "Assume one effective HSPA8 and DNAJB1 dimer per disassembly "
        "cycle. Count one ATP exchange and hydrolysis as a lower bound "
        "on repeated unzipping. Use 1 T encounters at unit inputs, "
        "1 T residence and rapid exchange with cytosolic nucleotides."
    )
    monomer: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    join = cycle(rate=assembly * monomer * monomer * monomer,
                 per_cycle=[spend(3, monomer), form(1, trimer)])
    exchange = cycle(rate=capture * trimer * helper * chaperone * atp,
                     per_cycle=[move(1, trimer, engaged), spend(1, helper),
                                spend(1, chaperone), move(1, atp, adp)])
    reset = cycle(rate=turnover * engaged,
                  per_cycle=[spend(1, engaged), form(3, inactive), form(1, helper),
                             form(1, chaperone), form(1, pi)], publish_extent=True)


helper = cell.stock(nucleus, "dnajb1_dimer", U)
trimer = cell.stock(nucleus, "hsf1_trimer", U)
engaged = cell.stock(nucleus, "hsf1_trimer_dnajb1_hspa8_atp", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    HsfRecovery(monomer=released, trimer=trimer, helper=helper, chaperone=retained,
                engaged=engaged, inactive=factor, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0.05 * U / T, source="Assume balanced nuclear delivery at one U dimer."),
    degradation(helper, 0.05 / T, source="Borrow HSPA8 20 T lifetime while free."),
    SharedDraw(pool=helper).named("nucleus_dnajb1_dimer_shared_draw"),
)
# Vary Hikeshi at fixed aggregate input. Count three HSF1 per trimer
# and engaged unit. Engaged retains HSPA8 with ATP in place of ADP.
start: dict[Stock, Quantity] = {helper: 1 * U, trimer: 0 * U, engaged: 0 * U}
