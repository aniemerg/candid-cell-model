"""R-HSA-9621035. EGR1 and Sp1 share the TF (F3) serum response region.

Measured. Cui 1996 (PMID 8576248, HeLa, human epithelial cells) maps
the serum response region of the human tissue factor promoter, -111
to +14 bp, and finds three 12-bp motifs in it. Gel shift with
competition, site mutation and antibody supershift showed each 12-bp
motif carries one EGR-1 and one Sp1 site that overlap by 6 bp, Sp1
constitutively present and EGR-1 induced. In reporters, the Sp1
sites carried basal promoter activity and both the Sp1 and the EGR-1
sites were needed for maximal induction by phorbol ester or serum.
Adams 2017 (PMID 28076410, PC12, 50 ng/ml NGF, 1 h ChIP) adds Egr1
occupancy above the Myog control at F3, better than twofold but only
approaching significance (one-tailed p = 0.056), so occupancy in a
neuronal context is suggestive, not established. Smith 2015 (PMID
26018600) is the review for what the product does: TF with factor
VII or VIIa starts the extrinsic cascade. UniProt P13726 gives 295
residues, a 1-32 signal peptide and a single-pass type I membrane
topology, which is why the chain takes the l06_secretory route.

Not measured here: any fold for the induced over the basal weight,
any association or dissociation constant, and whether Egr1 drives
the gene in a neuronal cell at all.

What is new. The cell already shares one nuclear Sp1 pool across
PDGFA, CDH1, KDR, CDKN2B, FASN, CDH11, TAF1, MIER1 and the snRNA
distal element (l07_lrrfip1 owns it, l07_sp1 its policy and
turnover), and one mobile nuclear EGR1 pool across its own gene, the
NAB2 site, the EP300 reporter, midnolin delivery, CDK5R1 and TRIB1
(l09_midn). Nothing made the two compete for the same DNA. Here
they do: one site cohort, mutually exclusive occupancy because the
measured sites overlap by 6 bp, Sp1 giving the basal completion
share and EGR1 the larger induced one. The message then takes the
shared SEC61-TRAP channel and ribosome, as CDH19 does, and the
shared signal peptidase of l06_cdh1_spc cuts the 1-32 peptide,
leaving signal-cleaved ER tissue factor and one signal fragment.

What becomes limiting, and who sees it. Free Sp1 and free EGR1 both
fall, and each occupied site holds one of them. Every Sp1 promoter
listed above and every EGR1 site listed above sees that directly,
and because the two factors exclude each other here, raising EGR1
also releases Sp1 back to its other promoters. Further out: the
message competes for ribosomes with every template, the engaged
chain reserves one SEC61-TRAP channel that CDH19 and the l06
soluble cohort also want, and the cleaved chain draws on the same
signal peptidase. The coagulation cascade itself is outside this
cell's boundary; the product stops at the ER.

Borrowed. The 1/(U T) open-dependent capture and 2 T residence that
l07_lrrfip1 uses for mutually exclusive occupancy at PDGFA, applied
unchanged to both factors so competition is isolated from affinity.
The l04_mnt completion share and denominator, and its message decay.
The l06_secretory 1/(U^2 T) capture and 1 T transit, and the
l06_cdh1_spc 1/T cleavage at a 1 U midpoint, both as CDH19 uses them.

Assumed. One factor per site. The induced weight is 3 times the
basal weight: the direction is measured, the number is not, and it
is the first thing to replace. 0.003 U of site equivalents, three
measured motifs at the 0.001 U synthetic locus weight of l04_nkx28.
Equal capture and release for Sp1 and EGR1, which the paper does not
support or refute. Isoform 2, the secreted form, the encrypted
surface state, and TF phosphorylation are not represented and are
unknown, not zero.

What the lumped cohort cannot do. Cui 1996 got the requirement for
both classes by mutating all three sites of one class in a reporter.
One additive site cohort cannot express a per-promoter requirement
for both, so here total output rises monotonically with EGR1
occupancy instead of peaking at a mix. Three explicit motifs per
promoter would be the replacement.

Conditional on a stimulated epithelial context: the sites are
genomic and present, while Sp1 and EGR1 both start at zero, so
nothing templates until a factor arrives. Compare free Sp1, free
EGR1, TF message and ER tissue factor at fixed Sp1 with and without
an EGR1 pulse, and watch PDGFA and the NAB2 site at the same time.
Count one factor and one site per occupied site, one ribosome and
one channel per engaged chain, both returned on delivery, and one
signal fragment per cut. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active as peptidase
from runs.contributions.l06_secretory import LuminalTransit, site
from runs.contributions.l07_lrrfip1 import VascularBinding, sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SerumResponseSite(VascularBinding):
    source = (
        "PMID 8576248. One factor per 12-bp motif, EGR-1 and Sp1 exclusive "
        "because their sites overlap by 6 bp. Borrow the l07_lrrfip1 "
        "mutually exclusive 1/(U T) capture and 2 T residence, equal for "
        "both factors so competition is isolated from affinity."
    )


class TfSerumResponse(Component):
    source = (
        "PMID 8576248. Sp1-occupied motifs carry basal activity and "
        "EGR-1-occupied motifs the inducible increment, direction measured "
        "in HeLa reporters, fold not reported in the abstract. Borrow the "
        "l04_mnt completion share and background denominator. Assume the "
        "induced weight is 3 times the basal weight, replaceable."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    basal_sites: Stock = reads_amount(U)
    induced_sites: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    induction = parameter(3, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive
        * (basal_sites + induction * induced_sites) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


class TfInsertion(LuminalTransit):
    source = (
        "UniProt P13726, 295 residues, signal 1-32, single-pass type I "
        "membrane. Borrow the l06_secretory 1/(U^2 T) capture and 1 T "
        "transit as CDH19 does. Elongation work and amino acids implicit."
    )


class TfSignalRemoval(CadherinSignalRemoval):
    source = "PMID 8576248 names no processing. Borrow the shared SPC 1/T and 1 U midpoint."


vacant, by_sp1, by_egr1 = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "tf_srr_vacant", "tf_srr_sp1", "tf_srr_egr1",
))
message, inactive, busy, new, product, signal = cytosolic = tuple(
    cell.stock(cytosol, "tf_" + key, U) for key in (
        "mrna", "inactive_mrna", "sec61_80s", "er_new", "er_cleaved", "er_signal",
    )
)
# Sp1 keeps its one policy, supply and loss in l07_sp1, mobile EGR1 its
# policy in l09_midn, the SEC61-TRAP channels theirs in l06_srpsec61 and
# ribosomes theirs in translation. The signal peptidase is read and
# retained, not spent. Only the vacant cohort declared here has two
# spenders, so it is the only stock that takes a policy in this file.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=vacant).named("l07b_tf_site_access"),
    SerumResponseSite(free=sp1, vacant=vacant, bound=by_sp1, opened=ac.opened,
                      closed=ac.closed).named("l07b_tf_sp1_binding"),
    SerumResponseSite(free=mobile, vacant=vacant, bound=by_egr1, opened=ac.opened,
                      closed=ac.closed).named("l07b_tf_egr1_binding"),
    TfSerumResponse(productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, basal_sites=by_sp1,
                    induced_sites=by_egr1, message=message).named("l07b_tf_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_tf_message_decay"),
    TfInsertion(template=message, channel=site, ribosome=tr.free,
                complex_=busy, lumen=new).named("l07b_tf_insertion"),
    TfSignalRemoval(enzyme=peptidase, chain=new, product=product,
                    signal=signal).named("l07b_tf_signal_removal"),
)
# Three measured 12-bp motifs at the 0.001 U synthetic locus weight.
start: dict[Stock, Quantity] = {
    vacant: 0.003 * U,
    **{s: 0 * U for s in (by_sp1, by_egr1, *cytosolic)},
}
