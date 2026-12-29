"""GLI3 repressor holds RUNX2 and keeps it off its DNA targets.

R-HSA-9008215: RUNX2 binds GLI3R. Its reference is PMID 18477452.

Measured, and it names the consequence. Ohba 2008 (PMID 18477452, Dev
Cell) found Ptch1-deficient cells showing accelerated osteoblast
differentiation, enhanced responsiveness to RUNX2 and reduced
generation of the repressor form of Gli3, and reported that Gli3rep
inhibited DNA binding by Runx2 in vitro, offering that as the
mechanism behind the high adult bone mass of Ptch1 heterozygotes. The
work is mouse and in vitro, and Hedgehog-Patched1 signalling supplies
the context; nothing here models the heterozygote, the syndrome or
cyclopamine.

Why a complex is the whole model. The measured effect is loss of DNA
binding, and in this cell that needs no extra term: RUNX2 held by the
repressor is RUNX2 that is not in the SP7 pair of l05_sp7, the
SMAD1:SMAD4 complex of l04_runx2_smad1, the HEY1 complex of
l04_runx2_hey1 or the BGLAP promoter states, and is not available to
the GSK3B complex, the SKP2, SMURF1 and FBXL15 tagging routes or the
mitotic CDK1 mark of l07_runx2_cdk1. Sequestration is the inhibition,
so the complex is given no activity of its own, and no fold change or
affinity is claimed because none is reported.

What else the states say. Each complex also holds one nuclear GLI3
repressor away from the GLI1 promoter it silences in
l09_gli3_processing, so RUNX2 relieves GLI3R repression of GLI1 by the
same act that disables itself. The sources do not report that
direction, and it is a consequence of counting one repressor per
complex rather than a claim; it is worth watching because it couples
osteoblast RUNX2 activity back into Hedgehog target output. The
repressor's own supply stays with its owner, where the processing
route makes it from the phosphorylated precursor, so how much of it
exists still follows Hedgehog state as that file models it.

Rates, borrowed. One GLI3 repressor per RUNX2 at the 1/(U T) capture
and 2 T residence of the nucleosome readers in l07_hmgn3, the values
this cell uses for its other one-to-one nuclear associations; the in
vitro binding assay gives no rate. Neither protein turns over here:
RUNX2 keeps its handling in l09_runx2_skp2 and its sharing policy in
l09_smurf1, the repressor its processing, entry and the policy added
for this second drawer in l09_gli3_processing. The complex is drawn
only by its own release.

Which partner limits. Both start absent: RUNX2 in l09_runx2_skp2 and
the repressor only as much as the processing route makes, so in the
generic baseline nothing assembles. Under a pulse the scarcer one
limits, and because the same repressor pool is also spending itself on
the GLI1 promoter, the two uses compete under one policy. Compare
matched RUNX2 across low and high repressor, and follow the complex,
the SP7, SMAD1 and HEY1 complexes, the silenced GLI1 promoter, and the
mitotic RUNX2 mark that has less substrate. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_gli3_processing import nuclear as gli3r
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class Runx2Gli3rContact(NucleosomeContact):
    source = (
        "R-HSA-9008215 and PMID 18477452: Gli3rep inhibited DNA binding "
        "by Runx2 in vitro. One repressor per RUNX2, at the 1/(U T) "
        "capture and 2 T residence used for the other one-to-one nuclear "
        "associations here. No affinity was reported, and the complex "
        "needs no activity: being held is the loss of DNA binding."
    )


held = cell.stock(nucleus, "runx2_gli3_repressor", U)
# Nuclear RUNX2 keeps its sharing policy with l09_smurf1 and the GLI3
# repressor the one added for this second drawer in l09_gli3_processing;
# both are only drawn here. The complex is drawn by its own release
# alone, and neither protein turns over in this file.
parts: tuple[Component, ...] = (
    Runx2Gli3rContact(reader=gli3r, free=runx2, bound=held).named("l07_runx2_gli3_repressor"),
)
# No complex at the start.
start: dict[Stock, Quantity] = {held: 0 * U}
