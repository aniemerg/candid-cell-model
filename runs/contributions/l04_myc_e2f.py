"""E2F occupies the MYC promoter slot and drives its message.

Reactome R-HSA-9618586 (release 99, nucleoplasm): E2F1 binds the
promoter of the MYC gene. Thalmeier et al. 1989 (Genes Dev 3:527,
PMID 2721961): nuclear factor E2F mediates basic transcription and
E1a trans-activation of the human MYC promoter. Hiebert et al. 1989
(PNAS 86:3594, PMID 2524830) reach the same conclusion for
E1A-dependent trans-activation. Weinmann et al. 2001 (Mol Cell Biol
21:6820, PMID 11564866) used chromatin immunoprecipitation to clone
E2F target promoters. None of these abstracts gives a rate, an
affinity or an occupancy.

Reused stocks, no new supply. E2F3:DP1 (l07_e2f) stands in for the
E2F1 of the event, which has no stock in this cell: it is the one
E2F dimer here, and l05_notch_e2f already borrows it the same way
for the NOTCH1 promoter. The MYC slot is the shared transcription
allocation of l12_ncoa5, whose one sharing policy sits in
l07_tcf7l2_myc, and the message and its Pol II weight are that
module's. Available RB1 (l07_e2f) masks the occupied promoter, as
at the E2F sites and at NOTCH1.

Model. Reuse E2FOccupancy unchanged: one E2F3:DP1 takes one vacant
MYC slot, open-chromatin dependent; one RB1 masks the occupied slot
and is released again; and the occupied, unmasked slot takes the
background Pol II allocation of l12_ncoa5 and adds to the existing
MYC message. This is the positive route the granulopoiesis events
place under C/EBP alpha control: l04_myc_cebpa now withholds this
occupied state rather than the bare slot.

What changes. MYC message gains a source that follows E2F3:DP1 and
falls with RB1, so the RB1 that CDK4, the phosphatases, TFAP2A and
RUNX2 compete for now reaches MYC as well as CDC6 and the E2F
sites. Each occupied MYC slot withdraws one E2F3:DP1 from the E2F
sites and the NOTCH1 promoter, and one slot from the Wnt loop,
LEF1:CTNNB1, the NICD1 ternary and ATAD2:ESR1. Downstream, MYC
message feeds the HuR-accessible pool, MYC:MAX dimers, the ODC1 and
miR-9-3 loci and the B56A and SCF handling of MYC protein. Include
the occupied and RB1-masked states in slot and E2F3:DP1 totals.

Assumed. One dimer per slot and one RB1 per occupied slot, with the
l07_e2f 1/(U T) binding and masking and 0.5/T release, and the
small occupied-promoter weight of l12_ncoa5. E2F1, E2F2 and E2F4
have no stock and are left out, unknown rather than zero. The E2F
element and the modelled slot are not claimed to overlap as DNA
contacts, following l07_tcf7l2_myc. E1a is an adenoviral protein and
is not represented: only the basic transcription direction of PMIDs
2721961 and 2524830 is used. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_e2f as e, transcription as tx
from runs.contributions.l12_ncoa5 import MycOutput, message, vacant
from runs.nuclear_inventory import cell, nucleus

active = cell.stock(nucleus, "myc_slot_e2f3_dp1", U)
masked = cell.stock(nucleus, "myc_slot_e2f3_dp1_rb1", U)
# E2F3:DP1 keeps its one policy in l05_notch_e2f, the MYC slot its own
# in l07_tcf7l2_myc and RB1 its own in l07_tfap2a. E2FOccupancy brings
# the one policy for the occupied state it forms here.
parts: tuple[Component, ...] = (
    e.E2FOccupancy(factor=e.factor, available=vacant, opened=ac.opened, closed=ac.closed,
                   active=active, rb=e.rb1, masked=masked).named("l04_myc_e2f_occupancy"),
    MycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=active, message=message).named("l04_myc_e2f_output"),
)
start: dict[Stock, Quantity] = {active: 0 * U, masked: 0 * U}
