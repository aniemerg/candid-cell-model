"""The GLI3 repressor silences the PTCH1 promoter the activator uses.

R-HSA-5612508, in Reactome's Hedgehog 'off' state: GLI3R binds the
PTCH1 promoter. Its references are PMIDs 16396903, 2105456 and
21801010.

Measured, and borrowed. Kinzler 1990 (PMID 2105456, Mol Cell Biol)
established that the GLI gene product is a nuclear protein binding
specific sequences in the human genome, which is the sequence-specific
occupancy this and the sibling events rest on. Hu 2006 (PMID 16396903,
Development) showed GLI3-dependent transcriptional repression of Gli1,
Gli2 and kidney patterning genes disrupting renal morphogenesis in
mouse, which is the repressor's direction at Hedgehog target promoters.
Hui 2011 (PMID 21801010) is a review, cited as one. None of them gives
an element position, occupancy or fold change for PTCH1, so the
repressive occupancy is asserted in the shape Reactome gives, with the
direction borrowed from the mouse targets Hu measured.

Where it acts, and why that is the point. l01_wdr11 already owns the
whole PTCH1 arm: the promoter site, its activation by a WDR11:GLI3
pair built from the full-length nuclear GLI3, the message, its decay,
translation into the ER and COPII export to the Golgi. The repressor
form of the same protein, which l09_gli3_processing makes from the
phosphorylated precursor and which already silences the GLI1 promoter
there, is given the same promoter here. So one gene now reads both
forms of GLI3 at one site: the full-length activator with WDR11 opens
it and the processed repressor closes it, and which form exists is set
by the processing route that Hedgehog state drives. That is the switch
the 'off' state is about, and it needed only the second occupancy.

Model. One repressor per promoter, taken into a silent state that has
no output, with the site returned intact on release; this reuses the
RepressorOccupancy of l09_gli3_processing unchanged, which is itself the
GliPromoter form of l01_gli3 at 1/(U T) recruitment and 2 T residence,
so the activator and the repressor are compared on one form and only
their occupancy differs. Treating the promoter as one footprint, so
that the two forms exclude each other, is the same coarse assumption
l01_wdr11 makes in giving it a single site, and it is what makes this a
switch rather than two independent inputs.

What another component sees. Each silenced promoter is one that the
WDR11:GLI3 activator cannot occupy, so less PTCH1 message, fewer
chains through the shared SEC61-independent ER entry and COPII
carriers of l11_copii, and less PTCH1 reaching the Golgi pool that
feeds the receptor states of l01_smo_entry, l02_gpc5, l12_hhip and the
SMO handling downstream. Less PTCH1 means less SMO inhibition, so the
repressor's action at this promoter pushes the pathway back toward
signalling, which is the negative feedback PTCH1 is known for and
which now emerges from the two occupancies rather than being asserted.
Each silenced promoter also holds one repressor away from the GLI1
promoter of l09_gli3_processing and from the RUNX2 complex of
l07_runx2_gli3r, all three drawing the one repressor pool under its
single policy there; the promoter site gained its own policy in
l01_wdr11 for this second drawer.

Conditional on the Hedgehog 'off' state: the repressor exists only as
much as the processing route makes it, and the WDR11 and GLI3 inputs
are optional in their owners, so nothing is silenced in the generic
baseline and the PTCH1 arm behaves as before. Compare matched
full-length GLI3 and WDR11 across low and high repressor, and follow
the activated and silenced promoter, PTCH1 message and Golgi arrival,
and the repressor that GLI1 and RUNX2 lose. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_wdr11 as gene
from runs.contributions.l09_gli3_processing import RepressorOccupancy, nuclear as gli3r
from runs.nuclear_inventory import cell, nucleus


class Ptch1Silencing(RepressorOccupancy):
    source = (
        "R-HSA-5612508 with PMIDs 2105456 and 16396903: sequence-specific "
        "GLI binding and GLI3-dependent repression of Hedgehog targets. "
        "One silent footprint per promoter, keeping the l01_gli3 values "
        "of 1/(U T) recruitment and 2 T residence that the activator and "
        "the GLI1 silencing both use. The site returns intact."
    )


silent = cell.stock(nucleus, "ptch1_promoter_gli3_repressor", U)
# The nuclear GLI3 repressor keeps its one policy in l09_gli3_processing,
# which already shares it with the GLI1 promoter and the RUNX2 complex of
# l07_runx2_gli3r. The PTCH1 promoter site keeps its declaration and
# start in l01_wdr11, where the policy for this second drawer was added.
# The silent state is drawn only by its own release.
parts: tuple[Component, ...] = (
    Ptch1Silencing(activator=gli3r, site=gene.site,
                   occupied=silent).named("l07_ptch1_gli3_repressor"),
)
# No silenced promoter at the start.
start: dict[Stock, Quantity] = {silent: 0 * U}
