"""C/EBP alpha p42 sequesters free CDK2 before it can take a cyclin.

R-HSA-9624120: CEBPA binds CDK2. Its references are PMIDs 11369759 and
11684017.

Measured, and it names the step precisely. Wang 2001 (PMID 11684017,
Mol Cell) found C/EBPalpha interacting directly with cdk2 and cdk4 and
arresting proliferation by inhibiting them, mapped a short growth
inhibitory region between amino acids 175 and 187, and reported that
C/EBPalpha inhibits cdk2 activity by blocking the association of cdk2
with cyclins; cdk4 and cdk2 activities were raised in C/EBPalpha
knockout livers. Harris 2001 (PMID 11369759, J Biol Chem) independently
showed CDK2 interacting with C/EBPalpha and C/EBPalpha cooperating with
p21 to inhibit CDK2 activity in vitro, independent of DNA binding.

So the mechanism is sequestration of the free kinase, not inhibition of
an assembled complex, and that is what is built: one nuclear p42 takes
one free CDK2 into a complex that cannot pair with cyclin E1, and both
return on release. Because Wang measured the block as loss of
cyclin association, this needs no separate inhibition term; holding the
monomer is the inhibition. The DNA-binding-independence Harris reports
is automatic here, since the complex is formed from the same free p42
pool that the MYC promoter contact of l04_myc_cebpa and the GATA2
contact of l07_gata2 draw, and holding it in this complex is simply one
fewer p42 available to them.

Not built, and unknown rather than zero. The event names CDK2 alone, so
CDK4, which the same paper covers, is not assigned. The p21 cooperation
of Harris 2001 is supported and would be the next step: this cell has
CDKN1A transcripts and p21 peptide equivalents in l04_eloa, l04_fxr1_dimer
and l09_psme3 but no free p21 protein pool wired to the kinase, so a
cooperative term would need that pool first. The p30 isoform is left
out for the same reason l04_myc_cebpa leaves it out of MYC silencing:
the growth inhibitory region Wang maps lies in the part p30 lacks, so
giving p30 the same activity would overstate it.

Rates, assumed. One p42 per kinase, with the 1/(U T) encounter and 2 T
residence this cell uses for its other one-to-one nuclear complexes,
taken unchanged from the inhibitor binding of l12_tgfb1i1. No affinity
or dissociation constant for this pair was found in the abstracts, and
neither paper gives a stoichiometry beyond one-to-one interaction.
Neither protein turns over here: p42 keeps its loss in l04_cebpa and
its sharing policy in l12_trib2, and free CDK2 keeps the class-level
allocation that the cyclin binding of l04_cdk2 brings with it.

What becomes limiting and what sees it. Free CDK2 is the partner that
is withdrawn, and the reaction that loses it is cyclin E1 binding in
l04_cdk2: fewer cyclin E1:CDK2 complexes mean less RB1 phosphorylation
at the E2F3-masked promoter, so E2F3 stays masked, fewer exposed E2F
sites drive their targets, and the refractory phosphorylated RB1 pool
grows more slowly. Free cyclin E1 accumulates instead, and the CDK2
routes of l05_a2cdk2, l06_cdkn3 and l09_ube2a_cdk1 see the same smaller
monomer pool. The complex also withdraws p42 from the E2F-occupied MYC
promoter it silences in l04_myc_cebpa and from the GATA2 contact, so
C/EBPalpha now reaches MYC by two opposite-signed routes at once:
directly, by silencing the E2F-occupied promoter, and indirectly, by
keeping E2F masked through this kinase. Which dominates is a result of
the rates.

Where the p42 comes from now. Until recently the CEBPA message had no
source at all; l07_cebpa_pparg gave it a PPARgamma:RXRA element with
the ASCOM core, so an adipocyte PPARgamma2 pulse now reaches CDK2
sequestration and the cell cycle through this complex. That is the
chain this change completes.

Conditional on a context that supplies p42: the CEBPA element and the
myeloid calreticulin pool are optional in their owners, so no complex
forms in the generic baseline. Compare matched CDK2 and cyclin E1 with
p42 absent and present, and follow free and cyclin-bound CDK2, masked
and exposed E2F3, refractory RB1, and the p42 that the MYC and GATA2
contacts lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_cdk2 as kinase
from runs.contributions.l04_cebpa import p42
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class KinaseSequestration(InhibitorBinding):
    source = (
        "PMIDs 11684017 and 11369759: C/EBPalpha binds CDK2 directly and "
        "blocks its association with cyclins. One p42 per free kinase. "
        "Borrow the 1/(U T) encounter and 2 T residence of l12_tgfb1i1 "
        "for a one-to-one nuclear complex; no affinity was reported. "
        "Both partners return intact on release."
    )


held = cell.stock(nucleus, "cebpa_p42_cdk2", U)
# Free p42 keeps its one policy in l12_trib2 and its loss in l04_cebpa;
# free CDK2 keeps the class-level allocation that the cyclin binding of
# l04_cdk2 carries. This complex is drawn only by its own release, so it
# needs no policy, and neither protein turns over here.
parts: tuple[Component, ...] = (
    KinaseSequestration(inhibitor=p42, partner=kinase.cdk2,
                        bound=held).named("l07_cebpa_p42_cdk2"),
)
# No complex at the start.
start: dict[Stock, Quantity] = {held: 0 * U}
