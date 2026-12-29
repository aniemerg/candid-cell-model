"""R-HSA-9031624. EGR1 on the ARC gene supplies the endocytic adaptor.

Measured. Adams 2017 (PMID 28076410, PC12 cells, 50 ng/ml NGF, 1 h
ChIP) lists Arc among the genes Egr1 occupies, as one of the targets
already known before that screen, and finds Arc occupancy still
significantly higher under NGF than under EGF at 3 h, which is the
sustained-ERK signature the paper is about. Mullenbrock 2011 (PMID
22065583) is the screen that put Arc in the set of genes preferentially
induced 2-4 h after NGF. Reactome records this event as a black box and
names EGR2, EGR3, FOS and JUNB as regulators alongside EGR1, citing
PMID 19193899, PMID 29559111, PMID 17898216 and PMID 17632064.

Not measured here: any rate, occupancy or fold at this promoter, and
the relative contribution of the five named factors.

What is new, and what it feeds. l04b_arc_endocytosis holds cytosolic
ARC with DNM2 and the complex they form for AMPA receptor endocytosis,
but ARC arrived only as a fixed effective supply with nothing behind
it, which for an immediate-early gene whose whole point is
activity-driven induction left the interesting part out. Put EGR1
behind it. One mobile nuclear EGR1 (l09_midn) occupies an ARC element,
the occupied element templates ARC message off the shared Pol II
completion share, and that message scales the one existing supply of
cytosolic ARC. No second source is added and the supply keeps its one
owner, so more EGR1 means more ARC available to DNM2 and more receptor
internalisation, after the delay of message and translation.

What becomes limiting. Free EGR1: each occupied element withholds one
from midnolin delivery, its own gene, the NAB2 site, the EP300
reporter, CDK5R1, TRIB1, the TF region, TPH1, the VGF GSG element and
the RRAD element, which is now a long list of sites competing for one
pool. Downstream, more ARC draws on the shared DNM2 pool that
l04b_arc_endocytosis allocates.

Borrowed. The 1/(U T) open-dependent capture and 2 T residence EGR1
has at its own gene in l04_egr1_auto, as the other EGR1 elements in
this cell use. The l04_mnt completion share per occupied element and
its message decay. The 0.001 U synthetic locus weight of l04_nkx28.
The 0.001 U message midpoint and the fractional induction law used for
NQO1 in l07_chd6 and for CDK5R1, TPH1 and MAPKAPK5.

Assumed. One EGR1 per element. The 0.1 U/T ceiling is illustrative and
is read against whatever loss l04b_arc_endocytosis gives the pool. The
supply absorbs ARC translation and its arrival at the endocytic site.
EGR2, EGR3, FOS and JUNB are named by the event and are not
represented here: EGR2 and FOS have stocks in this cell but nothing
assigns them to this element, and EGR3 has none, so all four are
unknown, not zero. ARC's other roles, the nuclear capsid-like one in
particular, are outside this file.

Conditional on a stimulated neuronal cohort: the element is present but
EGR1, ARC and DNM2 all start where their own modules put them, so
nothing is templated and the supply is unchanged by default. Compare
ARC message, available ARC, the ARC:DNM2 complex and receptor
internalisation with and without an EGR1 pulse at fixed DNM2. Count one
EGR1 and one element per occupied state. ARC keeps one supply and one
loss. Implemented and parsed only, not run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04b_arc_endocytosis as target, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ArcElement(PromoterBinding):
    source = (
        "R-HSA-9031624, PMID 28076410 (PC12, 50 ng/ml NGF, 1 h ChIP, with "
        "occupancy sustained at 3 h under NGF). One EGR1 per element. Borrow "
        "the open-dependent 1/(U T) capture and 2 T residence EGR1 has at its "
        "own gene in l04_egr1_auto."
    )


class ArcOutput(MNTTemplate):
    source = (
        "PMID 22065583, direction only: ARC is preferentially induced 2-4 h "
        "after NGF. Borrow the l04_mnt completion share per occupied element. "
        "No measured rate or fold at this promoter."
    )


class ArcDelivery(Component):
    source = (
        "Scale the one existing l04b_arc_endocytosis effective supply of "
        "cytosolic ARC. Borrow the 0.001 U message midpoint used for NQO1, "
        "CDK5R1 and TPH1, with at most 0.1 U ARC/T, illustrative. "
        "Translation and arrival at the endocytic site are absorbed here."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "arc_egr_site_vacant", "arc_egr_site_egr1",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "arc_induced_mrna", "arc_inactive_mrna",
))
supply, = (p for p in target.parts if isinstance(p, pt.Synthesis) and p.protein.key == target.arc.key)
# Mobile EGR1 keeps its one policy in l09_midn and cytosolic ARC its own in
# l04b_arc_endocytosis, which also keeps the supply and loss. Each stock
# declared here is drawn by a single component, and no other control acts on
# the ARC supply.
parts: tuple[Component, ...] = (
    ArcElement(free=mobile, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_arc_egr1_binding"),
    ArcOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("l07b_arc_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_arc_message_decay"),
    ArcDelivery(message=message, supply=supply.produce).named("l07b_arc_induced_supply"),
)
# The element is genomic and present; the stimulus is what is conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, *cytosolic)},
}
