"""MeCP2 represses the PTPN1 gene, the one source of active PTP1B.

Reactome R-HSA-9023549 (release 99): PTPN1 gene expression is
inhibited by MECP2. Krishnan et al. 2015 (J Clin Invest 125:3163,
PMID 26214522), mouse models of Rett syndrome: the PTPN1 gene, which
encodes PTP1B, is a target of MECP2, and disruption of MECP2
function was associated with increased levels of PTP1B. The same
work shows PTP1B is a negative regulator of tyrosine
phosphorylation of TRKB, the BDNF receptor, so the elevated
phosphatase is a barrier to BDNF signalling. The abstract gives no
promoter occupancy, fold change or rate.

Reused stocks, no new protein. Free nuclear MeCP2 is the pool of
l07_mecp2, which the methylated BDNF promoter, the background
methylated CpGs, the SIN3A and NCoR docks and the phospho forms all
draw on, with its one policy there. The product is the ER-anchored
active PTP1B of l11_ptpn1, whose supply was an optional pulse: this
gene becomes its source. That phosphatase already resets
insulin-receptor tails, the p62Dok cohort that feeds the NRAS reset
of l02_dok1_ptpn1, growth hormone receptor pTyr487 in l05_ghr_reset
and MUNC18c pTyr521 in l05_stxbp3.

Model, the mirror of the BDNF cohort. Supply 0.001 U of PTPN1
promoter equivalents, the background locus weight. Here the vacant
promoter is the productive state, taking the l04_mnt completion
share, and one free MeCP2 silences it; both return on release. The
message decays through the shared route and is translated on shared
ribosomes into the active phosphatase. PTP1B is tail-anchored on the
cytosolic face of the ER, so no SEC61 or COPII step is used and the
anchoring is absorbed into the completion.

What changes. MeCP2 now reaches the same pathway twice over, in
opposite directions: in l07_mecp2 it silences BDNF itself, and here
it silences the phosphatase that opposes the receptor for it. So
losing MeCP2 both raises BDNF message and raises PTP1B, which is the
arrangement the paper describes. Downstream, more PTP1B means faster
resets of the insulin receptor, p62Dok and so NRAS loading, GHR
pTyr487 and MUNC18c pTyr521, and each silenced promoter is one MeCP2
withheld from BDNF, from background CpGs and from the corepressor
docks. Sum vacant and silenced for promoters.

Assumed. One MeCP2 per promoter, with the contact values of the
other MeCP2 sites: the repression is measured, the rate is not.
Treating the silenced promoter as wholly unproductive is an upper
bound on a level change reported as an increase in PTP1B. The
measured TRKB link cannot be drawn here: the TrkB of l05_ntrk2
carries no resolved receptor phosphotyrosine state, since its
BDNF-bound pairs are assumed primed, so PTP1B has nothing on that
receptor to reverse. That step is unknown here, not zero, and its
absence means the BDNF arm of the paper is represented only through
the shared MeCP2 pool. The hepatocyte MeCP2 half-lives in the queue
note are not mapped to T and no MeCP2 loss is added. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_mecp2 import mecp2
from runs.contributions.l11_ptpn1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PtpnSilencing(PromoterBinding):
    source = (
        "R-HSA-9023549; PMID 26214522: PTPN1 is a MECP2 target and "
        "PTP1B rises when MECP2 function is lost. One MeCP2 per "
        "promoter. Borrow the open-dependent 1/(U T) encounter and 2 T "
        "residence used for the other MeCP2 sites. Not measured."
    )


class PtpnOutput(MNTTemplate):
    source = (
        "PMID 26214522, direction only. The vacant promoter takes the "
        "l04_mnt completion share; the MeCP2-bound promoter writes "
        "nothing, an upper bound on the measured increase."
    )


vacant, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "ptpn1_promoter", "ptpn1_promoter_mecp2",
))
message, inactive, engaged = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "ptpn1_mrna", "ptpn1_inactive_mrna", "ptpn1_ribosomes",
))
# Free MeCP2 keeps its one policy in l07_mecp2 and the active
# phosphatase its own in l11_ins_ptpn1; this module only adds to that
# pool. Every stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    PtpnSilencing(free=mecp2, vacant=vacant, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_ptpn1_mecp2_binding"),
    PtpnOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=vacant, message=message).named("l04_ptpn1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_ptpn1_message_decay"),
    # Translation is the one source of the ER-anchored active phosphatase
    # beyond the optional pulse of l11_ptpn1. Tail-anchored insertion is absorbed.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=active).named("l04_translate_ptpn1"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, silenced: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
