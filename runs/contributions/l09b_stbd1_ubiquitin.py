"""Ubiquitinated STBD1 is held out of glycogen packaging, then lost or
returned.

UniProtKB 2026_04 PTM section for STBD1 O95210 records ubiquitination,
citing PMID 24837458. That reference is a site-identification study:
it establishes that the modified form exists, not what becomes of it.
So the direction here is stated as an assumption, and the element is
built so that the assumption can be switched off: the modified pool
has both fates, and setting the removal rate high recovers a purely
protective reading while setting it to zero recovers a purely
destructive one. No effect is claimed as measured.

Which form, and how its fate differs. The free carrier of l09_stbd1 is
the form that binds glycogen through CBM20 and seals cargo for GAA to
digest. This element moves carrier into a modified pool that does not
bind glycogen, so the existing glycophagy function sees less carrier
while that pool is occupied: fewer sealed patches, less lysosomal
glycogen through l09_gaa. The modified form then either goes to the
protease, leaving peptide material, or has its chain removed and
returns to the carrier pool intact. The protein is conserved across
all three states; no state creates or discards it silently.

Reused processes and shared pools. Marking spends one charged
ubiquitin package from l09_fem1a, shared with the FEM1A, STUB1 and
KLHL12 clients. Destruction runs through the finite cytosolic
proteasome capacity of l09_turnover with the delivery and processing
components every other client uses, so it competes with them and
hands the slot back on completion. The free carrier keeps its
declaration, start, supply, loss and share policy in l09_stbd1, which
owns them; this element adds no second loss for it.

Values and what they absorb. No E3 ligase is identified for STBD1 in
the cited work, so `marking` is an effective rate that absorbs ligase
abundance, identity and chain length, with the donor still debited so
the ubiquitin is paid for; 0.1 per U per T at unit carrier and donor
is assumed. Chain removal uses 0.1 per T, the 10 T tagged-pool
residence used for the other cohorts in this cell, also assumed. The
measured 1.43e6 copies per cell and the 53.1 and 51.1 h hepatocyte
half-lives (PMID 35579278 EV2 Tab3 row 2805; PMID 29449567 Data 2 row
7471) are context only: neither is mapped to U or T here, and neither
is used as a loss rate, since l09_stbd1 already owns the carrier's
loss. Ubiquitin entering the protease is not credited back, as in
l09b_smad3_proteasome.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import (Component, Quantity, Stock, T, U, cycle, flow, form,
                       move, parameter, reads_amount, spend)
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_stbd1 import carrier
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarrierMarking(Component):
    source = __doc__
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    marking = parameter(0.1 / (U * T), nonnegative=True)
    mark = cycle(rate=marking * client * donor,
                 per_cycle=[move(1, client, marked), spend(1, donor)],
                 publish_extent=True)


class ChainRemoval(Component):
    source = (
        "Assume the modified form can be restored, since the cited PTM "
        "evidence shows the site and not a committed fate. 0.1 per T, a "
        "10 T mean residence, matches the other tagged cohorts of this "
        "cell. Deubiquitinase abundance and chain length are absorbed; "
        "the released ubiquitin is not credited to the free pool, because "
        "recharging needs E1, E2 and ATP this element does not own."
    )
    marked: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    removal = parameter(0.1 / T, nonnegative=True)
    revert = flow(source=marked, target=restored, rate=removal * marked, publish_total=True)


marked = cell.stock(cytosol, "ub_stbd1", U)
occupied = cell.stock(cytosol, "proteasome_ub_stbd1", U)
products = cell.stock(cytosol, "ub_stbd1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    CarrierMarking(client=carrier, donor=donor, marked=marked).named("l09b_mark_stbd1"),
    # The modified pool is drawn by both fates, so its one share policy sits
    # here with the declaration.
    Access(pool=marked).named("l09b_ub_stbd1_access"),
    ChainRemoval(marked=marked, restored=carrier).named("l09b_stbd1_chain_removal"),
    Delivery(extracted=marked, available=free, occupied=occupied).named("l09b_deliver_ub_stbd1"),
    Process(bound=occupied, free=free, products=products).named("l09b_process_ub_stbd1"),
)
# Illustrative start: all three new pools empty, so the route is silent until
# STBD1 is supplied in l09_stbd1, which starts optional. Compare sealed
# glycogen cargo and lysosomal glycogen in l09_gaa with the removal rate at
# zero and with it raised, at a matched STBD1 and glycogen pulse.
start: dict[Stock, Quantity] = {marked: 0 * U, occupied: 0 * U, products: 0 * U}
