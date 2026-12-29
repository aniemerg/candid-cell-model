"""PRC2 carries DNMT3A to DNA, trading K27 writing for de novo methylation.

Reactome R-HSA-212269 (release 99, nucleoplasm): DNMT1, DNMT3A and
DNMT3B with PRC2 methylate cytosine and histone H3. Measured:
- Vire et al. 2006 (Nature 439:871, PMID 16357870): the Polycomb
  group protein EZH2 directly controls DNA methylation, interacting
  with the DNA methyltransferases and being required for their
  binding at target promoters.
- Kuzmichev et al. 2002 (Genes Dev 16:2893, PMID 12435631): the
  histone methyltransferase activity of a human multiprotein complex
  containing Enhancer of Zeste.
The other two references (PMIDs 24074865, 23326524) were not read.
No abstract gives an affinity, a stoichiometry or a rate.

Reused stocks, nothing new. The enzyme that carries the mark is the
EZH2 core with AEBP2 of l07_aebp2, which writes H3K27 me1 and me2 and
is returned by AEBP2 exchange. The methyltransferase is the free
DNMT3A reader of l07_kdm4a, drawn by K36-dock recruitment, the CBX4
SUMO transfer, the DNMT3L pair of l04_dnmt3l and its own loss, with
its one policy in l07_cbx4_sumo. The substrate is the unmodified CpG
dyad pool of l12_dnmt3b, the product the hemimethylated pool of
l07_dnmt1, and the donor nuclear SAM of l07_kmt2a.

Model. One active PRC2 takes one free DNMT3A into a reversible
complex, the interaction the paper reports. The complex initiates
methylation of an unmodified dyad, one SAM to SAH, and is retained,
so PRC2 acts as the carrier rather than as a faster enzyme: the
coefficient is the 0.3/(U² T) that every de novo route in this cell
uses, and no stimulation factor is claimed.

What the changed form distinguishes, and what it costs. The complex
is the only form in which DNMT3A reaches DNA without the K36me2
docks, which is the point of the measurement: PRC2 is required for
the methyltransferase to be at its target. The cost is on both
sides. Every complex formed is one EZH2 core withheld from H3K27
mono- and dimethylation, so PRC2's own mark slows while it carries
the DNMT, and one DNMT3A withheld from the K36 docks, from the
DNMT3L pair and from CBX4 tagging. The product enters the
hemimethylated pool, so DNMT1 maintenance and then MeCP2, MBD2 and
MBD3L1 occupancy and TET2 oxidation all see more, and the complex
competes with the recruited DNMT3A and DNMT3B and with my DNMT3L
pairs for the same dyads and the same SAM.

Assumed. A 1:1 complex with the 1/(U T) contact and 2 T residence of
other nuclear contacts. No K4me0 accessibility gate is applied here,
unlike the ADD-dependent routes, since the carrier is what places
this enzyme. DNMT1 and DNMT3B, the other members the event lists,
are not carried: DNMT1 reaches DNA through UHRF1 in l09_uhrf1 and
l04_uhrf1_hemi, and giving DNMT3B a second carrier as well would
repeat this one without new evidence; both are unknown here, not
zero. The histone half of the event is already l07_aebp2's and is
not written again. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_aebp2 import active as prc2
from runs.contributions.l07_dnmt1 import hemi
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kdm4a import a as dnmt3a
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l12_dnmt3b import empty
from runs.nuclear_inventory import cell, nucleus


class CarrierPairing(NucleosomeContact):
    source = (
        "R-HSA-212269; PMID 16357870: EZH2 interacts with the DNA "
        "methyltransferases and is required for their binding at target "
        "promoters. Assume a 1:1 complex, 1/(U T) contact and 2 T "
        "residence, as for other nuclear contacts. No measured affinity."
    )


class CarriedInitiation(Component):
    source = (
        "PMID 16357870: EZH2 controls DNA methylation at its targets. "
        "Keep the 0.3/(U² T) coefficient every de novo route in this "
        "cell uses, so the carrier places the enzyme rather than "
        "speeding it. One SAM per dyad and the complex is retained. "
        "No gate on H3K4me0 is applied, since PRC2 does the placing."
    )
    complexed: Stock = reads_amount(U)
    dyad: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=activity * complexed * dyad * donor,
        per_cycle=[move(1, dyad, single), move(1, donor, spent)], publish_extent=True,
    )


complexed = cell.stock(nucleus, "ezh2_core_aebp2_dnmt3a", U)
# Free DNMT3A keeps its one policy in l07_cbx4_sumo, the unmodified
# dyads theirs in l07_dnmt3a and nuclear SAM its own in l07_kmt2a. The
# EZH2 core gains a second draw here, so its one policy is added in its
# owner's file, l07_aebp2. The complex is retained by catalysis, so
# only its release draws it.
parts: tuple[Component, ...] = (
    CarrierPairing(reader=prc2, free=dnmt3a, bound=complexed).named("l04_prc2_dnmt3a_pairing"),
    CarriedInitiation(complexed=complexed, dyad=empty, single=hemi, donor=sam,
                      spent=sah).named("l04_prc2_dnmt3a_initiation"),
)
start: dict[Stock, Quantity] = {complexed: 0 * U}
