"""R-HSA-9612076. The ELK1:SRF ternary complex at the EGR1 and EGR2 SREs.

Already present, and what is missing. The cell marks ELK1 at Ser383
with nuclear ERK2 and strips it again with a phosphatase (l07_elk1),
holds free and S103-phosphorylated SRF dimers (l07_srf_s103), and
builds SRF:pELK1 ternary complexes, but only on FOS SREs. At the
EGR1 promoter, l04_egr1_sre loads marked CREB1 together with marked
SRF and says in as many words that ELK1 there is not separated. The
EGR2 promoter had only the Schwann SOX10 and Oct6 enhancer of
l04_pou3f1 feeding its message. So the ternary complex factor arm of
both genes was missing. This adds it.

Measured. McMahon 1995 (PMID 7823924, B cells, antigen receptor
cross-linking) finds five serum response elements in the egr-1
promoter, that of the two critical ones each can mediate maximal
induction in the absence of the other, that adjacent Ets motifs are
necessary for induction, and that the egr-1 SRE/Ets sites carry a
multiprotein ternary complex of an SRF homodimer with an Ets-family
member, as the c-fos SRE does. Qureshi 1991 (PMID 2040600) finds the
v-Src-responsive region of the Egr-1 promoter contains four SREs and
that deleting them sequentially drops the response to basal. Pagel
2011 (PMID 22053691) reviews five SREs in the Egr-1 promoter and
names Elk-1 as the ternary complex factor bridging SRF-driven
transcription to the Raf/MEK/ERK pathway. Adams 2017 (PMID 28076410)
is the PC12 ChIP context for the EGR1 arm.

Not measured here: any rate or occupancy, how much a ternary complex
raises output over a bare SRF dimer, and, for the EGR2 promoter,
anything at all; that arm rests on the Reactome annotation alone and
is built at the same borrowed scales so it can be replaced on its own.

Model. One free SRF dimer loads an open promoter, then one Ser383-
marked ELK1 docks on the loaded dimer, which is the order the
adjacent Ets motifs imply, and the ternary complex templates the
gene's existing message. The EGR1 arm uses the responsive promoter
cohort l04_egr1_auto already owns, so an SRF-loaded promoter is not
also EGR1-occupied, NAB-masked, or CREB1-and-SRF loaded by
l04_egr1_sre: all four routes draw the same open promoters. The EGR2
arm declares its own small SRE cohort, separate from the MSE
enhancer, and feeds the same EGR2 message l04_pou3f1 translates.

What becomes limiting, and who sees it. Free SRF dimers: every
loaded promoter here holds one away from the FOS SREs and from the
RSK S103 transfer that supplies the marked pool, which in turn
supplies the EGR1 promoter loading of l04_egr1_sre. Marked ELK1:
every ternary complex holds one away from the FOS SREs, from the
T417 branch and from the phosphatase that would return it to the
free pool. Open EGR1 promoters: a loaded promoter cannot be occupied
by EGR1 or masked by NAB. Downstream, more EGR1 message means more
ADAR3 hold, TAP export, translation and mobile EGR1, which then
reaches its own gene, the NAB2 and EP300 sites, CDK5R1, TRIB1, the
TF region, TPH1, VGF and RRAD; more EGR2 message means more nuclear
EGR2 for the HOXB3 enhancer, ID2, ID4, MPZ, NAB2 and RRAD. So this
file is the input side of most of the EGR work in this cell.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for the dimer load, and the l07_srf_s103 ElkDock, one
marked ELK1 per loaded dimer at 1/(U T) with a 2 T dwell, and its
SreOutput weight per ternary complex, which is the l04_mnt
completion share. 0.001 U of synthetic locus weight for the EGR2
cohort, as l04_pou3f1 uses for its own enhancer.

Assumed. One SRF dimer and one marked ELK1 per promoter. One
effective SRE equivalent per promoter rather than five: this is a
lumping choice, but a mild one, since McMahon 1995 shows either
critical SRE alone gives maximal induction. The Ser383 form stands
in for the multiply phosphorylated p-4S,T366 ELK1 the event names;
Ser383 is the ERK site this cell already makes and the other sites
are unknown here, not zero. The S103-phosphorylated dimer branch is
not given its own ternary route, so the measured S103 gain does not
reach these promoters. The Ets motif is not a separate stock. The
two CREs and the EGR1 binding site Pagel 2011 lists on this promoter
are handled by l04_egr1_sre and l04_egr1_auto, not here.

Conditional on an ERK-stimulated nucleus: marked ELK1 needs nuclear
ERK2, SRF dimers and both promoter cohorts start at zero in their
own modules, so nothing templates by default. Compare EGR1 and EGR2
message, mobile EGR1 and the FOS SRE output with and without marked
ELK1 at fixed SRF dimers, and again with and without an open EGR1
promoter cohort, which separates the ternary route from EGR1's own
autoregulation. Count one dimer and one promoter per loaded state
and one extra marked ELK1 per ternary complex, all returned on
release. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import (
    l04_egr1_auto as own, l04_pou3f1 as pou, l07_elk1 as elk, l07_srf_s103 as sre,
    transcription as tx,
)
from runs.contributions.l04_adarb2 import targets
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EgrSreLoading(PromoterBinding):
    source = (
        "PMID 7823924, PMID 2040600: SRF homodimers occupy the egr-1 SRE/Ets "
        "sites and the response is SRE-dependent. One free dimer per open "
        "promoter. Borrow the l04_nkx28 open-dependent 1/(U T) capture and "
        "2 T residence, matching the FOS SRE loading of l07_srf_s103."
    )


class EgrElkDock(sre.ElkDock):
    source = (
        "PMID 7823924 for the adjacent Ets motif being necessary, PMID "
        "22053691 for Elk-1 as the ternary complex factor. One marked ELK1 "
        "per loaded dimer, docking after it. Borrow the l07_srf_s103 1/(U T) "
        "capture and 2 T dwell unchanged."
    )


class EgrSreOutput(sre.SreOutput):
    source = (
        "PMID 7823924, direction only. Match the FOS output per ternary "
        "complex, which is the l04_mnt completion share. No measured gain "
        "over a bare dimer at these promoters."
    )


egr1_docked, egr1_ternary, egr2_vacant, egr2_docked, egr2_ternary = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "egr1_gene_srf", "egr1_gene_srf_pelk1",
        "egr2_sre", "egr2_sre_srf", "egr2_sre_srf_pelk1",
    )
)
# Free SRF dimers and marked ELK1 keep their one policy each in
# l07_srf_s103 and l07_elk1, and the open EGR1 promoter cohort keeps its one
# in l04_egr1_auto. Both messages are owned elsewhere, by l04_adarb2 and
# l04_pou3f1, and are only added to here. Of the stocks declared above the
# two loaded states have two spenders each, release and ELK1 docking, so
# they take a policy; the EGR2 vacant cohort and both ternary states have
# one spender each.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=egr1_docked).named("l07b_egr1_sre_docked_access"),
    RemodelerAccess(pool=egr2_docked).named("l07b_egr2_sre_docked_access"),
    EgrSreLoading(free=sre.plain, vacant=own.gene, bound=egr1_docked, opened=ac.opened,
                  closed=ac.closed).named("l07b_egr1_sre_loading"),
    EgrElkDock(scaffold=egr1_docked, partner=elk.marked,
               assembled=egr1_ternary).named("l07b_egr1_sre_elk1"),
    EgrSreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=egr1_ternary, message=targets["egr1"][0]).named("l07b_egr1_sre_output"),
    EgrSreLoading(free=sre.plain, vacant=egr2_vacant, bound=egr2_docked, opened=ac.opened,
                  closed=ac.closed).named("l07b_egr2_sre_loading"),
    EgrElkDock(scaffold=egr2_docked, partner=elk.marked,
               assembled=egr2_ternary).named("l07b_egr2_sre_elk1"),
    EgrSreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=egr2_ternary, message=pou.message).named("l07b_egr2_sre_output"),
)
# One synthetic locus weight for the EGR2 SRE cohort. The EGR1 cohort is
# declared and started in l04_egr1_auto and is not restarted here.
start: dict[Stock, Quantity] = {
    egr2_vacant: 0.001 * U,
    **{s: 0 * U for s in (egr1_docked, egr1_ternary, egr2_docked, egr2_ternary)},
}
