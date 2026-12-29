"""R-HSA-9613210. EGR1 or EGR2 at the RRAD promoter buffers Cav beta2.

Occupancy. Reactome annotates EGR1 and EGR2 together at the RRAD
promoter and cites Svaren 2000 (PMID 10984481), the adenoviral EGR1
microarray and RT-PCR screen for EGR1 target genes in a prostate
carcinoma line. Its abstract names other gene classes, not RRAD, so
the gene identification rests on that paper's tables and on the
Reactome annotation, not on anything checked here. Both factors are
put on one element because EGR1 and EGR2 read the same GC-rich
consensus; Cao 1990 (PMID 2109185) measured EGR1 binding CGCCCCCGC
with high affinity in a zinc-dependent way.

What RRAD then does is the measured part. Wang 2010 (PMID 19926875,
adult rat cardiomyocytes, adenovirus and RNAi) concludes that Rad
buffers Cav beta to modulate L-type channel activity: Rad binds the
Cav beta subunit and so regulates channel trafficking and activity.
Threefold Rad overexpression suppressed L-type current by 60 percent,
the calcium transient by 42 percent and contractility by 38 percent;
about 70 percent Rad knockdown raised them by 50, 52 and 58 percent.
The dominant negative S105N behaved like overexpression on current.
Chang 2007 (PMID 18056528) adds that Rad message and protein are
lower in human failing hearts and that Rad restrains hypertrophy
through CaMKII. Zhu 1999 (PMID 10611312) identifies nm23 as the Rad
GAP, which also reloads GTP on Rad. UniProt P55042 gives 308 residues
and 33.2 kDa.

Not measured here: the transcription rate or fold at the promoter,
whether EGR2 binds it as well as EGR1, any binding constant for Rad
with beta2, and the stoichiometry of that complex.

What is new, and what it feeds. The cell already assembles a
cardiac beta2-containing Cav1.2 cohort (l01_cacnb2) on the shared
alpha1C pore of l08_cavassembly: free beta2 assists alpha1C folding,
the folded pair takes a processed alpha2delta1, and the assembled
channel transits to the surface, where opening feeds entry, store
release and SERCA demand through l12_cav12. Free beta2 arrived as a
pulse with nothing acting on it. Now EGR1 or EGR2 occupies an RRAD
element, the occupied element templates RRAD message, that message
loads shared ribosomes to make cytosolic Rad, and Rad captures free
beta2 into a complex that cannot fold alpha1C. So an EGR pulse
lowers beta2-containing channel assembly, surface delivery and
conducting channels, and with them calcium entry and SERCA demand.
Rad is released again when the complex dissociates, so the buffer is
reversible and the beta2 is not destroyed.

What becomes limiting. Free beta2, which is the point of the Wang
2010 reading, and which alpha1C folding, the CaV1.3 and CaV1.4
cohorts and now the Rad buffer all request. That pool already had a
proportional allocation policy, but it sat in l08_cav13, a user
rather than the owner; this change moves it unchanged into
l01_cacnb2, where the declaration and starting amount already live,
so the pool keeps exactly one policy. At the gene, free EGR1 and
free EGR2: an occupied element
withholds one EGR1 from midnolin delivery, its own gene, the NAB2
site, the EP300 reporter, CDK5R1, TRIB1, the TF region, TPH1 and the
VGF GSG element, or one EGR2 from the HOXB3 enhancer, the ID2 and
ID4 promoters and MPZ. The message also competes for ribosomes.

Borrowed. The l04_id2_egr2 EgrTwoBinding capture, 1/(U T) on
accessible promoters with 2 T residence, used unchanged for both
factors so competition at the element is isolated from affinity. The
l04_mnt completion share per occupied element and its message decay.
The l07_esbaf45 1/(U T) capture and 2 T residence for the Rad-beta2
complex. Translation completion is scaled by mass on the l04_cebpa
convention, 35.9 kDa at 1/T against 33.2 kDa, so 1.081/T. Free Rad
loss borrows the 10 T free-factor scale; its own lifetime is unknown
here, not zero. 0.001 U of synthetic locus weight from l04_nkx28.

Assumed. One factor per element and one beta2 per Rad. EGR1 and EGR2
occupied elements template at the same weight, which the evidence
neither supports nor refutes. The Rad GTPase cycle and its nm23 GAP,
the CaMKII route of Chang 2007, Rad's membrane association and its
reported effect on glucose metabolism are not represented and are
unknown, not zero. The buffer acts on free beta2 only, not on beta2
already folded with alpha1C, which matches Wang 2010's reading that
Rad regulates trafficking rather than stripping assembled channels,
but is not separately measured.

Conditional on a cell that supplies the cardiac route: the element
is present, but EGR1, EGR2, beta2, the pore and alpha2delta1 all
start where their own modules put them, which is zero, so an EGR
pulse changes channel assembly only where the partners are supplied.
Compare free beta2, folded alpha1C-beta2, surface and conducting
channels with and without an EGR pulse at fixed beta2, pore and
alpha2delta1 input; Wang 2010's threefold-overexpression numbers are
the behaviour to test against, not a result claimed here. Count one
factor and one element per occupied element, and one Rad and one
beta2 per complex. Rad is returned on dissociation. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_cacnb2 import beta2
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_id2_egr2 import EgrTwoBinding
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RradElement(EgrTwoBinding):
    source = (
        "R-HSA-9613210, PMID 10984481 for the gene and PMID 2109185 for the "
        "shared GC-rich consensus EGR1 and EGR2 both read. One factor per "
        "element, exclusive. Borrow the l04_id2_egr2 1/(U T) accessible "
        "encounter and 2 T residence, equal for both factors."
    )


class RradOutput(MNTTemplate):
    source = (
        "R-HSA-9613210, direction only. Borrow the l04_mnt completion share "
        "per occupied element, the same weight for an EGR1- and an "
        "EGR2-occupied element. No measured rate or fold at this promoter."
    )


class RadBetaBuffer(BAF45Binding):
    source = (
        "PMID 19926875: Rad binds the Cav beta subunit and thereby regulates "
        "L-type channel trafficking and activity, which the paper reads as "
        "Rad buffering Cav beta. One beta2 per Rad, both returned on "
        "dissociation. Borrow the l07_esbaf45 1/(U T) capture and 2 T "
        "residence; no constant is reported for this pair."
    )


vacant, by_egr1, by_egr2 = element = tuple(cell.stock(nucleus, key, U) for key in (
    "rrad_egr_site_vacant", "rrad_egr_site_egr1", "rrad_egr_site_egr2",
))
message, inactive, engaged, rad, buffered = cytosolic = tuple(
    cell.stock(cytosol, key, U) for key in (
        "rrad_mrna", "rrad_inactive_mrna", "rrad_ribosomes", "free_rrad", "rrad_cacnb2",
    )
)
# Mobile EGR1 keeps its one policy in l09_midn and nuclear EGR2 its one in
# l01_mpz. Free beta2 is declared and started in l01_cacnb2 and now carries
# its one policy there too, moved with this change out of l08_cav13, which
# only uses the pool. No policy for it is added here. Of the stocks declared
# here, the vacant
# element and free Rad each have two spenders and take a policy; the rest
# have one. Translation makes Rad, so no effective synthesis is added.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=vacant).named("l07b_rrad_element_access"),
    RemodelerAccess(pool=rad).named("l07b_rrad_protein_access"),
    RradElement(free=mobile, vacant=vacant, bound=by_egr1, opened=ac.opened,
                closed=ac.closed).named("l07b_rrad_egr1_binding"),
    RradElement(free=egr2, vacant=vacant, bound=by_egr2, opened=ac.opened,
                closed=ac.closed).named("l07b_rrad_egr2_binding"),
    RradOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=by_egr1, message=message).named("l07b_rrad_output_egr1"),
    RradOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=by_egr2, message=message).named("l07b_rrad_output_egr2"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_rrad_message_decay"),
    # 308 aa, 33.2 kDa (UniProt P55042) on the l04_cebpa mass convention.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=rad,
                   turnover=(35.9 / 33.2) / T).named("l07b_rrad_translation"),
    RadBetaBuffer(scaffold=rad, partner=beta2, assembled=buffered).named("l07b_rrad_beta2_buffer"),
    degradation(rad, 0.1 / T, source="Borrow the 10 T free-factor lifetime; Rad's own is unknown."),
)
# One synthetic locus weight; both factors and the cardiac partners start at zero.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (by_egr1, by_egr2, *cytosolic)},
}
