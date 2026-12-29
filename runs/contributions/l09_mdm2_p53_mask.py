"""MDM2 holds nuclear p53 off its promoters without tagging it.

Complex Portal CPX-759 (ECO:0000353): TP53 P04637 and MDM2 Q00987,
copy numbers unresolved. The complex regulates transcription: MDM2
binds the N-terminal transactivation domain of p53 and conceals it.
PMID 8875929 (crystal structure, MDM2 N-terminal domain with a p53
peptide): the same p53 residues that contact the transcription
machinery sit in the MDM2 cleft. PMID 14707283 reviews the
interaction. The peptide affinity reported in the structural work
(sub-micromolar, as recalled) is not mapped to U.

The cell uses MDM2 on p53 for SUMO facilitation (l07_mdm2_sumo) and
for donor-dependent priming before UBE4B (l09_ube4b). Without a
donor package MDM2 did nothing to p53, so its oldest known effect
was missing. Add the reversible pair. One free nuclear MDM2 of
l09_arf holds one competent p53 set of l07_jup. A held set cannot
bind the SFN or CDKN1A promoters, be primed, or be sumoylated, and
the MDM2 in it is closed to its other partners.

What limits: at the default the p53 input, which is zero until
supplied. With p53 present, free nuclear MDM2 limits. It starts at
0.5 U and is also drawn by 5S RNP and PAK1IP1 retention, PIAS1,
RUNX3 and RPS7 capture, caspase-2 cutting and p53 priming. The
shared substrate is the competent p53 set and the
products to follow are its promoter complexes, sfn_p53 and
cdkn1a_p53, which fall as the pair forms, and the 5S RNP-held MDM2
of l05_rpl5, which releases p53 by taking MDM2 away. Priming in
l09_ube4b stays a lumped encounter of the free pools. Routing it
through this pair is the natural replacement and is left to that
owner. Silent without a p53 input.

Compare SFN and CDKN1A promoter occupancy at equal p53 across
nuclear MDM2 and 5S RNP supply. Count one MDM2 and one p53 set in
the held stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_jup import p53
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class TransactivationMasking(InhibitorBinding):
    source = (
        "CPX-759, PMID 8875929. Assumed 1/(U T) encounter and 2 T "
        "residence, the values of the borrowed binding law. One "
        "MDM2 per p53 set. Phosphorylation of the p53 N terminus, "
        "which weakens the contact after DNA damage, is not resolved."
    )


masked = cell.stock(nucleus, "mdm2_masked_p53_sets", U)
parts: tuple[Component, ...] = (
    TransactivationMasking(inhibitor=mdm, partner=p53, bound=masked).named("l09_mdm2_p53_masking"),
    # l09_mdm4_p53 adds MDM4 to the pair beside its release. One policy, published here.
    Access(pool=masked).named("l09_mdm2_masked_p53_access"),
)
# Free MDM2 keeps the policy in l09_casp2 and free p53 sets the one in l09_rnf38.
start: dict[Stock, Quantity] = {masked: 0 * U}
