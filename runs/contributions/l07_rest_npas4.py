"""R-HSA-9768764. REST:CoREST on the NPAS4 promoter and Intron I.

Measured. Bersten 2014 (PMID 24291638, embryonic stem cells and
non-neuronal cells) shows NPAS4 mRNA is actively repressed by
REST/NRSF, which binds multiple sites within both the promoter and
Intron I of NPAS4, and that repression correlates with CTCF binding
within Intron I. The same paper shows the NPAS4 3'UTR is targeted by
miR-203 and miR-224, miR-224 being expressed from an intron of the
GABRE gene, and sets the context: NPAS4 is brain-restricted,
activity-induced, tightly coupled to neuronal depolarisation, and
controls inhibitory synapse genes and the excitatory/inhibitory
balance.

Not measured here: how many RE1 sites lie in each region, any rate
or occupancy, and how much of the repression is CoREST-dependent
rather than REST-intrinsic.

What is new. Both ends of that paper were already in this cell, but
unconnected. l04_znf335 and l07_znf335_rest run the REST promoter,
message, translation and loss, and build a free REST:CoREST complex
from the shared RCOR1-HDAC2-KDM1A pool of l07_corest; that complex
did its K4me2 and K4me1 removal in solution, with no DNA site to sit
on. l06_npas4 owns the NPAS4 message, its translation into new
protein and the miR-224 arm of the same paper, but nothing made that
message: it could only be supplied. This change is the missing
middle. A small RE1 cohort stands for the promoter and Intron I
regions together. One REST:CoREST complex docks on a vacant element,
the docked complex runs the same KDM1A chemistry at the locus, and
only vacant elements template NPAS4 message. So the gene now has a
transcriptional source, that source is REST-repressible, and the
message it makes is the one miR-224 and AGO2 already act on.

The message also needed a sink. It had only reversible sequestration
by the miR-224 effector, which was sound while the pool was supplied
by hand but would let it accumulate without bound once something
templates it. This change adds the standard decay beside it and, for
that reason, adds the message pool's one allocation policy to its
owner l06_npas4, since capture and decay now both draw on it.

What becomes limiting, and who sees it. The free REST:CoREST
complex: every docked element withholds one from the solution K4
erasure of l07_znf335_rest and from the HMG20B route of l04_hmg20b,
which shares that same complex. Behind it, the shared
RCOR1-HDAC2-KDM1A pool is drawn by REST capture, SAMD1 CpG sites,
the TAL1 route at EPB42, HES1 silencing and the K18ac deacetylation
of l07_hdac1_k18, so a large NPAS4 cohort reaches all of them. The
docked erasure uses the same H3K4 me2, me1 and me0 pools the KMT2A
cycle writes and releases formaldehyde and peroxide equivalents into
the shared nuclear pools. Downstream, more NPAS4 message means more
AGO2 and TNRC6C demand in the miR-224 route and more ribosome
starts, both already owned by l06_npas4.

Borrowed. The l07_hmgn3 reader contact, 1/(U T) with 2 T residence,
as l07_samd1 and l07_znf335_rest use for CoREST docking. The
l07_lsd1 K4Oxidation unchanged, including its 0.5/T turnover and the
PMID 16223729 Km ratios. The l04_mnt completion share and background
denominator for the de-repressed output, and the shared message
decay, 0.25/T shortening and 0.5/T clearance.

Assumed. One REST:CoREST complex per element, and 0.002 U of element
equivalents: two measured regions, the promoter and Intron I, at the
0.001 U synthetic locus weight of l04_nkx28. The paper says multiple
sites within each region, so one equivalent per region is a lumping
choice and an upper bound on what one complex can silence. Docked
elements template nothing at all, also an upper bound. Transcription
writes straight to the cytosolic message, lumping processing and
export, as l04_pou3f1 does for its own gene. The CTCF correlation in
Intron I, the miR-203 arm, and NPAS4's own ARNT-family partner and
inhibitory-synapse targets are not represented and are unknown, not
zero.

Conditional on the context the paper measured: repression was shown
in embryonic stem cells and non-neuronal cells, where REST is
present. The element cohort is supplied here, but REST needs its own
ZNF335-dependent promoter and the CoREST pool to form the complex,
and both start where their own modules put them, so the gene runs
de-repressed until REST arrives. Compare NPAS4 message, new NPAS4
protein, docked elements, the free REST:CoREST complex and H3K4 me2
with and without a REST pulse at a fixed CoREST pool, and again with
and without the miR-224 pulse l06_npas4 already compares. Count one
complex and one element per docked state. The complex is returned on
release and the enzyme is retained at every oxidation. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import (
    l06_npas4 as target, l07_lsd1 as lsd, l07_znf335_rest as rest,
    transcription as tx, translation as tr,
)
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.expression_inventory import cytosol
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Re1Docking(NucleosomeContact):
    source = (
        "R-HSA-9768764, PMID 24291638: REST binds multiple sites in the NPAS4 "
        "promoter and Intron I and represses the message. One REST:CoREST "
        "complex per element equivalent. Borrow the l07_hmgn3 reader contact, "
        "1/(U T) with 2 T residence, as l07_znf335_rest uses for the same "
        "complex. No constant is reported for this site."
    )


class Npas4Output(MNTTemplate):
    source = (
        "PMID 24291638, direction only: REST actively represses NPAS4 mRNA, so "
        "only unoccupied elements template. Borrow the l04_mnt completion "
        "share per de-repressed element, writing to the cytosolic message "
        "l06_npas4 owns. No measured rate or fold."
    )


class Re1Erasure(lsd.K4Oxidation):
    source = (
        "PMID 10449787 for REST-CoREST association, carried over from "
        "l07_znf335_rest. Run the same KDM1A chemistry on the docked complex "
        "at the locus, with FAD retained and one formaldehyde and one "
        "peroxide equivalent per oxidation. Local K27 substrates are outside "
        "this pulse, as in the solution route."
    )


vacant, silenced = element = tuple(cell.stock(nucleus, key, U) for key in (
    "npas4_re1_vacant", "npas4_re1_rest_corest",
))
inactive = cell.stock(cytosol, "npas4_inactive_mrna", U)
# The free REST:CoREST complex keeps its one policy in l04_hmg20b, the shared
# RCOR1-HDAC2-KDM1A pool its one in l09_jade2, the H3K4 me0, me1 and me2
# states theirs in l07_prdm7, l07_lsd1 and l07_lsd2, and the NPAS4 message
# its one in l06_npas4, added there with this change because capture and
# decay now both draw on it. Each stock declared here has a single spender.
parts: tuple[Component, ...] = (
    Re1Docking(reader=rest.held, free=vacant, bound=silenced).named("l07b_npas4_re1_docking"),
    # REST docking here and the DREAM docking of l04_npas4_dream both
    # draw the vacant locus, so its one policy sits here with the owner.
    RemodelerAccess(pool=vacant).named("l07b_npas4_re1_vacant_access"),
    Re1Erasure(active=silenced, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
               carbon=lsd.released, oxidant=lsd.peroxide).named("l07b_npas4_re1_k4"),
    Npas4Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=vacant, message=target.message).named("l07b_npas4_output"),
    tr.MessageDecay(message=target.message, inactive=inactive).named("l07b_npas4_message_decay"),
)
# Two measured regions, the promoter and Intron I, at one locus weight each.
start: dict[Stock, Quantity] = {vacant: 0.002 * U, silenced: 0 * U, inactive: 0 * U}
