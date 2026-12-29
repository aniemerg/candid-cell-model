"""C/EBP alpha p42 silences the MYC slot through its E2F contact.

Reactome R-HSA-9618582 (release 99, nucleoplasm): CEBPA binds the
MYC gene:E2F1 complex. Johansen et al. 2001 (Mol Cell Biol 21:3789,
PMID 11340171), a C/EBPalpha-inducible myeloid line with
representational difference and array screens: c-Myc is negatively
regulated by C/EBPalpha, and an E2F binding site in the c-Myc
promoter is the cis-acting element critical for that negative
regulation. D'Alo' et al. 2003 (Blood 102:3163, PMID 12869508): the
amino-terminal and E2F interaction domains are both critical for
C/EBPalpha-driven granulopoietic development. Keeshan et al. 2003
(Blood 102:1267, PMID 12702500): the transactivation function of
C/EBPalpha is required for granulocytic differentiation. No
affinity, occupancy or fold change is given in these abstracts.

Reused stocks, no new supply. Nuclear C/EBP alpha p42 is the
translated pool of l04_cebpa, an optional myeloid template whose
two isoforms share one message. The MYC slot is the shared
transcription allocation declared in l12_ncoa5 and owned for sharing
by l07_tcf7l2_myc, which the Wnt loop, LEF1:CTNNB1, the NICD1
ternary, ATAD2:ESR1 and the SMAD:RBL1 repressor already compete
for. E2F3:DP1 (l07_e2f) stands in for the E2F1 of the event, which
has no stock: the contact rate is scaled by its saturable
availability, and it is read, not spent, so no new share is needed.

Model. One p42 takes one vacant MYC slot into a silenced state at a
rate proportional to E2F3:DP1 over a 1 U half response, and returns
both on release. The silenced slot has no output: MYC message comes
only from the occupied states of the other routes.

What limits. At promoter scale the 0.001 U of slots limits, not
either protein, so the silenced state competes directly with every
other MYC route for the same allocation. Without myeloid C/EBP
alpha, zero by default, nothing is withheld. As p42 rises, MYC
message and the HuR-accessible MYC pool fall, and with them MYC:MAX
dimers, the ODC1 and miR-9-3 loci, and the B56A dephosphorylation
and SCF handling of MYC protein. Each silenced slot also withdraws
one p42 from the GATA2 contact of l07_gata2 for its residence. Sum
vacant, this silenced state and the other occupied states for slots.

Assumed. One p42 per slot, the 1/(U T) encounter and 2 T residence
used for other nuclear promoter contacts, and a 1 U half response
for the E2F requirement. The p30 isoform is deliberately left out:
it lacks the amino-terminal region that PMID 12869508 and PMID
12702500 report as required, so giving it the same repression would
overstate it. Its own effect here is unknown, not zero. The E2F
site and the slot are not claimed to overlap as DNA elements, in
keeping with l07_tcf7l2_myc. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_cebpa import p42
from runs.contributions.l07_e2f import factor
from runs.contributions.l12_ncoa5 import vacant
from runs.nuclear_inventory import cell, nucleus


class CebpaMycSilencing(Component):
    source = (
        "R-HSA-9618582; PMIDs 11340171 and 12869508: C/EBPalpha "
        "negatively regulates c-Myc through an E2F site in its "
        "promoter and needs its E2F interaction domain. Assume one "
        "p42 per slot, 1/(U T) encounter and 2 T residence, with the "
        "rate scaled by available E2F3:DP1 over an assumed 1 U half "
        "response. E2F is read, not consumed. Not measured."
    )
    repressor: Stock = reads_amount(U)
    e2f: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=association * repressor * slot * e2f / (half + e2f),
        per_cycle=[spend(1, repressor), move(1, slot, silenced)],
        publish_extent=True,
    )
    leave = cycle(rate=release * silenced,
                  per_cycle=[form(1, repressor), move(1, silenced, slot)])


silenced = cell.stock(nucleus, "myc_slot_cebpa_p42", U)
# The MYC slot keeps its one policy in l07_tcf7l2_myc and p42 its own
# in l12_trib2, which already covers the GATA2 contact and p42 loss.
# The silenced state is drawn only by its own release.
parts: tuple[Component, ...] = (
    CebpaMycSilencing(repressor=p42, e2f=factor, slot=vacant,
                      silenced=silenced).named("l04_myc_cebpa_p42_silencing"),
)
start: dict[Stock, Quantity] = {silenced: 0 * U}
