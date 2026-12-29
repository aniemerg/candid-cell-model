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
two isoforms share one message. The substrate is the E2F-occupied
MYC promoter of l04_myc_e2f, in which E2F3:DP1 stands in for the
E2F1 of the event: that is the MYC gene:E2F1 complex the event
names, built on the shared transcription slot of l12_ncoa5 that the
Wnt loop, LEF1:CTNNB1, the NICD1 ternary, ATAD2:ESR1 and the
SMAD:RBL1 repressor also compete for.

Model. One p42 takes one E2F-occupied MYC promoter into a silenced
ternary state and both return on release. The silenced state keeps
its E2F dimer and its slot but makes no message, so the measured
negative regulation acts on the E2F route and not on the Wnt, LEF1
or NICD1 routes, which have their own occupied states.

What limits. At promoter scale the 0.001 U of slots limits, not
either protein, and the substrate exists only while E2F3:DP1 holds
the slot: with no E2F there is nothing for C/EBP alpha to bind,
which is the measured requirement for the E2F element. Without
myeloid C/EBP alpha, zero by default, nothing is withheld. As p42
rises, the E2F-driven share of MYC message and the HuR-accessible
MYC pool fall, and with them MYC:MAX dimers, the ODC1 and miR-9-3
loci, and the B56A dephosphorylation and SCF handling of MYC
protein. Silencing also shields that slot from RB1 masking, and
each silenced promoter withdraws one p42 from the GATA2 contact of
l07_gata2 for its residence. Sum the vacant slot, the E2F-occupied,
RB1-masked and silenced states and the other routes' occupied
states for slots, and the last three for E2F3:DP1.

Assumed. One p42 per occupied promoter, with the 1/(U T) encounter
and 2 T residence used for other nuclear promoter contacts. The
p30 isoform is deliberately left out:
it lacks the amino-terminal region that PMID 12869508 and PMID
12702500 report as required, so giving it the same repression would
overstate it. Its own effect here is unknown, not zero. Whether
C/EBP alpha displaces the dimer or binds beside it is not resolved:
the dimer is retained, which keeps the slot accounted for.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_cebpa import p42
from runs.contributions.l04_myc_e2f import active
from runs.nuclear_inventory import cell, nucleus


class CebpaMycSilencing(Component):
    source = (
        "R-HSA-9618582; PMIDs 11340171 and 12869508: C/EBPalpha "
        "negatively regulates c-Myc through an E2F site in its "
        "promoter and needs its E2F interaction domain. Assume one "
        "p42 per E2F-occupied promoter, 1/(U T) encounter and 2 T "
        "residence. The dimer is retained. Not measured."
    )
    repressor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * repressor * occupied,
        per_cycle=[spend(1, repressor), move(1, occupied, silenced)],
        publish_extent=True,
    )
    leave = cycle(rate=release * silenced,
                  per_cycle=[form(1, repressor), move(1, silenced, occupied)])


silenced = cell.stock(nucleus, "myc_slot_e2f3_dp1_cebpa_p42", U)
# p42 keeps its one policy in l12_trib2, which already covers the GATA2
# contact and p42 loss. The E2F-occupied promoter keeps the policy that
# E2FOccupancy brings with it in l04_myc_e2f, and that covers vacating,
# RB1 masking and this silencing together. The silenced state is drawn
# only by its own release.
parts: tuple[Component, ...] = (
    CebpaMycSilencing(repressor=p42, occupied=active,
                      silenced=silenced).named("l04_myc_cebpa_p42_silencing"),
)
start: dict[Stock, Quantity] = {silenced: 0 * U}
