"""CPX-7462. Hand the CCNB2 CHR from B-MYB-MuvB to MMB-FOXM1.

What was missing. l07_lin54 assembles MuvB on the CCNB2 CHR element and
lets free MYBL2 convert the NF-Y-primed site into ccnb2_mmb, which drives
the CCNB2 template, CCNB2 translation, the CDK1 partition and GM130
phosphorylation. The annotated complex here is not that one: CPX-7462 is
Myb-MuvB *with FOXM1*, and FOXM1 is the subunit this cell already counts
but never recruits to MuvB.

Which subunit limits active assemblies. Free FOXM1. The MuvB core, the
NF-Y trimer and free MYBL2 are already limiting upstream in l07_lin54; the
step added here consumes one competent_foxm1 (l04_foxm1, whose single
Access policy stays there) and one ccnb2_mmb state per MMB-FOXM1 assembly,
with the same reversible 1/(U T) encounter and 2 T dwell the other CCNB2
assemblies use. So the complex cannot form without FOXM1 even when MuvB
and B-MYB are plentiful, and FOXM1 spent here is FOXM1 unavailable to the
SKP2 promoter of l04_foxm1, the PP2A route of l06_foxm1_pp2a, the phospho
states of l10_foxm1 and l10_cdk4: four components see the draw.

Material and the product followed. The MMB state and FOXM1 are both spent
into the complex and both returned on release, so nothing is created or
lost and the handover is a change of state, not a duplicate site. The
assembled complex then licenses its own Pol II completion share on the same
shared productive pool, against the same ACTB and ALDH2 background, and
adds to the one ccnb2_mrna pool l07_lin54 owns. From there the existing
chain carries it: CCNB2 translation on shared ribosomes, cyclin B2, the
CDK1 partition and Golgi GM130 phosphorylation. Because the FOXM1-bound
form no longer counts as plain ccnb2_mmb, the B-MYB share falls as the
FOXM1 share rises, which is the sequential handover rather than two
independent activators on one element.

Evidence.
- PMID 22391450 (Sadasivam, Duan and DeCaprio, Genes Dev 2012) measured
  that the MuvB complex sequentially recruits B-Myb and then FoxM1 to
  mitotic gene promoters in human cells, and that FoxM1 contributes the
  late transcriptional activation. This is the measured basis for both the
  order and the handover modelled here.
- PMID 30224471 (Guiley et al., PNAS 2018) resolved the Myb-MuvB assembly
  structurally, supporting one B-MYB per MuvB scaffold, which l07_lin54
  already assumes and this file does not change.
- PMID 22064854, carried by l07_lin54, placed DREAM and B-MYB-MuvB at the
  human CCNB2 CHR in distinct phases; the FOXM1 form is added on the same
  element rather than on a new promoter, so no second CCNB2 locus appears.

Measured, borrowed, assumed. The sequential recruitment and the identity of
the limiting subunit are measured, in human cell lines. The association and
release constants are borrowed unchanged from the ChrAssembly form of
l07_lin54 (1/(U T), 2 T dwell), which is explicitly an assumed structural
pulse, not a measured FOXM1-MuvB affinity; a measured constant should
replace it. The Pol II completion weighting is borrowed from the MNT
template (PMC7029127). That the FOXM1 complex carries the same per-site
completion weight as the B-MYB complex is assumed: PMID 22391450 shows
FoxM1 is required for full late expression but gives no weight ratio, so
this file deliberately changes which activator occupies the site rather
than asserting a fold increase. Phosphorylation of FOXM1 and of B-MYB by
CDK and PLK, which times the handover in vivo, is not represented, so the
assembly here responds to abundance alone and absorbs that timing; the
FOXM1 phospho states of l10_foxm1 remain a separate pool. No cell-cycle
switch is introduced, consistent with l07_lin54.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare competent FOXM1 supplied and withheld at matched MYBL2 and NF-Y for
ccnb2_mmb, the MMB-FOXM1 complex, ccnb2_mrna, cyclin B2 and the SKP2
promoter occupancy that competes for the same FOXM1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_foxm1 import factor as foxm1
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_lin54 import ChrAssembly, active as mmb, message as ccnb2_message
from runs.nuclear_inventory import cell, nucleus


class FoxM1Template(MNTTemplate):
    source = (
        "Borrow the MNT Pol II completion weighting (PMC7029127) for the "
        "MMB-FOXM1 form of the CCNB2 CHR, matching the ccnb2_template share "
        "of l07_lin54 per occupied site. Absorbs initiation, capping and "
        "splicing into one effective completion share."
    )


# One new stock, owned here: the FOXM1-bound CCNB2 CHR complex. The MMB
# state and competent FOXM1 keep their declarations, starting amounts and
# policies in l07_lin54 and l04_foxm1. This pool is read by the template and
# spent only by release inside the assembly, so it needs no policy here.
complex_site = cell.stock(nucleus, "ccnb2_mmb_foxm1", U)

parts: tuple[Component, ...] = (
    ChrAssembly(scaffold=mmb, partner=foxm1,
                assembled=complex_site).named("l04b_ccnb2_foxm1_recruitment"),
    FoxM1Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=complex_site, message=ccnb2_message).named("l04b_ccnb2_foxm1_template"),
)
# No complex before FOXM1 arrives.
start: dict[Stock, Quantity] = {complex_site: 0 * U}
