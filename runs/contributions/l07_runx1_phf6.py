"""RUNX1 and PHF6 hold each other away from their other partners.

R-HSA-9988697: RUNX1 binds PHF6. Reactome files it under "RUNX1
interacts with co-factors whose precise effect on RUNX1 targets is not
known", and that caveat is part of the evidence, not a footnote to it.
The event's references are PMIDs 37061424, 21514168, 38418452 and
40577964.

What the references are. PMIDs 37061424 (Gaurav 2023, Trends Biochem
Sci, non-histone binding functions of PHD fingers) and 21514168
(Sanchez 2011, same journal, the PHD finger as an epigenome reader) are
reviews, cited here as reviews and not as primary measurements. PMID
38418452 (Kubota 2024, Nat Commun) analyses PHF6 mutant myeloid
neoplasia, which is where this partnership was characterised; what is
modelled is the ordinary molecular interaction between two normal
nuclear proteins, with no mutant form, no disease state and nothing
clinical. No affinity, stoichiometry beyond association, residence time
or transcriptional direction is available from any of them.

So the honest model is a complex and nothing more. Reactome says the
effect on RUNX1 targets is not known, so this file assigns the complex
no transcriptional output, no recruitment and no modification: one
RUNX1 and one PHF6 per unit, forming and releasing, counted in both
protein balances. Giving it an effect on a RUNX1 target would be
invention; giving it none makes the sequestration explicit and leaves
the direction to whoever measures it. That the complex does nothing
here is a statement about the evidence, not a claim that it does
nothing in a cell.

What it still changes, which is the point of building it. Both
partners are contested. Free nuclear RUNX1 of l05_runx1_notch4 is drawn
by the EP300 pair of l04_runx1_ep300 and the junction route of
l04b_tjp1_runx1, under its one policy there; nucleoplasmic PHF6 of
l07_phf6_nurd is partitioned between NuRD and the GBAF complex in
l07_phf6_gbaf, under its policy there, and the nucleolar pool of
l01_phf6 is separate. Each complex formed therefore withholds one RUNX1
from EP300 acetylation and from its other partner, and one PHF6 from
the NuRD and GBAF partition that l07_phf6_gbaf was built to compare. So
the answer to which free partner becomes limiting is whichever of the
two is supplied less, and both chromatin-remodeller allocations and the
RUNX1 coactivator pair see it.

Rates, borrowed. One PHF6 per RUNX1 at the 1/(U T) capture and 2 T
residence of the nucleosome readers in l07_hmgn3, the same values
l07_phf6_gbaf uses for PHF6's other association, so the two PHF6
partnerships are compared on one form and only their supplies decide.
Neither protein turns over here: RUNX1 keeps its translation and
handling in l06_runx1 and l05_runx1_notch4, PHF6 its own in
l07_phf6_nurd, and the complex is drawn only by its own release, so it
needs no policy.

Compare matched RUNX1 and PHF6 with this association off and on, and
follow the complex, the RUNX1:EP300 pair, the PHF6:NuRD and PHF6:GBAF
partition, and the free pools behind them. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_phf6_nurd import free as phf6
from runs.nuclear_inventory import cell, nucleus


class Runx1Phf6Contact(NucleosomeContact):
    source = (
        "R-HSA-9988697 and PMID 38418452 for the association; PMIDs "
        "37061424 and 21514168 are reviews. One PHF6 per RUNX1, at the "
        "1/(U T) capture and 2 T residence of the readers in l07_hmgn3, "
        "matching PHF6's other association in l07_phf6_gbaf. No affinity "
        "was reported, and the complex is given no activity because "
        "Reactome states its effect on RUNX1 targets is not known."
    )


held = cell.stock(nucleus, "runx1_phf6", U)
# Free RUNX1 keeps its policy in l05_runx1_notch4 and nucleoplasmic
# PHF6 its own in l07_phf6_nurd; both are only drawn here. The complex
# is drawn by its own release alone, so it needs no policy, and neither
# protein turns over in this file.
parts: tuple[Component, ...] = (
    Runx1Phf6Contact(reader=phf6, free=runx1, bound=held).named("l07_runx1_phf6_contact"),
)
# No complex at the start.
start: dict[Stock, Quantity] = {held: 0 * U}
