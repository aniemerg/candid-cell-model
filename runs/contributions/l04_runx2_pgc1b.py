"""ERRalpha with PGC-1beta is the second coactivator arm at RUNX2.

Reactome R-HSA-8939938 (release 99, nucleoplasm): ESRRA:PPARG1CB binds
the RUNX2 gene promoter. Kammerer et al. 2013 (Mol Cell Endocrinol
PMID 23403054) is the same reference as for the PGC-1alpha complex:
estrogen receptor alpha and estrogen-related receptor alpha regulate
the Runx2-I isoform from the distal promoter. The abstract names no
coactivator paralog, so which of the two serves this receptor at this
promoter is Reactome's reading, and no element, occupancy, fold change
or rate is given.

The paralog arm of l04_runx2_esrra. That module built the ERRalpha
complex with the deacetylated, doubly phosphorylated PGC-1alpha of
l10_pgc1a. Reactome lists PGC-1beta as a separate event with the same
receptor on the same promoter, and this cell has that coactivator as
the nuclear PPARGC1B of l03_alas1_promoter, which the ALAS1, ATP5F1B
and CYCS promoters use with NRF1. So the arm is built the same way,
with the same class and rates: nothing measured distinguishes the two
coactivators here.

Reused stocks, nothing new. Available ERRalpha is the pool of
l03_esrra and PGC-1beta that of l03_alas1_promoter, each with its one
policy in its own file. The promoter cohort, its policy, the message,
its decay and the translation into eligible RUNX2 all stay with
l04b_runx2_esr1, and the concerted occupancy class is the one in
l04_runx2_esrra.

What changes. The promoter now has four inputs: the estrogen element,
the DLX5 homeodomain element and these two receptor:coactivator
complexes, all alternatives on one promoter copy. The two coactivators
are not interchangeable in the rest of the cell, so which arm carries
RUNX2 depends on what else is running: PGC-1alpha is spent by the
mitochondrial biogenesis promoters and the ERRalpha locus, PGC-1beta
by ALAS1, ATP5F1B and CYCS with NRF1. Each occupied element is one
ERRalpha withheld from its own locus and one coactivator withheld from
those routes. Downstream, more RUNX2 reaches SP7 pairing, the SMAD6
OSE2 element, the BGLAP and COL1A1 promoters, the HEY1 and HDAC6
holds, the ZNF521 attenuation and SKP2 tagging.

Assumed. One receptor and one coactivator per promoter, the 1/(U² T)
concerted association and 2 T residence of l04_runx2_esrra, and the
same completion share as the other arms: all borrowed from that
module, since the sources separate the two complexes without
measuring either. PGC-1beta here is a single nuclear pool with no
acetylation or phosphorylation states, unlike PGC-1alpha, so the
arms differ in that respect through their owners and not through any
choice made here. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04b_runx2_esr1 as gene, transcription as tx
from runs.contributions.l03_alas1_promoter import beta
from runs.contributions.l03_esrra import receptor
from runs.contributions.l04_runx2_esrra import CoactivatedElement
from runs.nuclear_inventory import cell, nucleus


class BetaCoactivatedElement(CoactivatedElement):
    source = (
        "R-HSA-8939938; PMID 23403054. The same receptor and promoter as "
        "l04_runx2_esrra with PGC-1beta in place of PGC-1alpha. Rates "
        "borrowed whole from that arm: nothing measured separates them."
    )


occupied = cell.stock(nucleus, "runx2_distal_promoter_esrra_pgc1b", U)
# ERRalpha keeps its one policy in l03_esrra, PGC-1beta its own in
# l03_alas1_promoter and the distal promoter its own in
# l04b_runx2_esr1. This state is drawn only by its own release.
parts: tuple[Component, ...] = (
    BetaCoactivatedElement(factor=receptor, coactivator=beta, vacant=gene.vacant, opened=ac.opened,
                           closed=ac.closed, bound=occupied).named("l04_runx2_pgc1b_binding"),
    gene.Runx2DistalOutput(productive=ac.productive, actb=tx.actb_available,
                           aldh2=tx.aldh2_available, available=occupied,
                           message=gene.message).named("l04_runx2_pgc1b_output"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
