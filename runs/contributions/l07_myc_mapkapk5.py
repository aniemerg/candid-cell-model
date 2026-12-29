"""R-HSA-5687115. MYC drives MAPKAPK5 and closes the MK5-Myc loop.

Measured. Kress 2011 (PMID 21329882, Mol Cell; siRNA screen of the
human kinome, colorectal lines and carcinomas) identifies MAPKAPK5,
that is MK5 or PRAK, as a negative regulator of Myc expression, and
works out the whole circuit: MK5 is required for expression of
miR-34b and miR-34c, which bind the MYC 3'UTR and so hold down Myc
translation; MK5 turns those on by phosphorylating FoxO3a, which
sends FoxO3a to the nucleus; and expression of MK5 is in turn
directly activated by Myc, which makes the circuit a negative
feedback loop. The paper notes MK5 is downregulated in colon
carcinomas, so the loop is broken there. Hornbeck 2011 (PMID
21329875) is the commentary on the same issue, and Moens 2012 (PMID
22800433) reviews the ERK3/4-MK5 pathway's opposed roles in tumours.

Not measured here: any rate, occupancy or fold at the MAPKAPK5
promoter, and whether MYC acts there with MAX or with another
partner. Reactome records the event as a black box.

What is new. Every other arm of that loop is already in this cell
and the loop was open at exactly one place. l12_mk5 holds active
cytosolic MK5, which marks HSPB1 at Ser82 and competes with ACTB for
it, and l11_foxo3_s215 takes that same kinase on to FOXO3 Ser215,
nuclear entry of the marked form, the shared MIR34B/C primary RNA and
miR-34b and miR-34c acting on the MYC and NOTCH1 messages. l01_mapk6
and l11b_mk5_relocation hold its ERK3 and ERK4 partners. But MK5
itself arrived only as a fixed effective supply with nothing behind
it, so Myc could be repressed by MK5 and never raise it. This change
is that missing arm: one MYC-family:MAX dimer of l05_mir93_locus
occupies a MAPKAPK5 E-box, the occupied element templates MAPKAPK5
message off the shared Pol II completion share, and that message
scales the one existing supply of active MK5. No second source is
added and the supply keeps its one owner.

So the loop now runs in the model as the paper describes it: MYC
raises MK5, MK5 marks FOXO3 at Ser215, nuclear FOXO3 raises the
MIR34B/C primary RNA, and the mature guides hold down the MYC
message. Opening it again is a single change to the E-box cohort,
which is this cell's version of the MK5 downregulation Kress reports
in colon carcinoma.

What becomes limiting, and who sees it. The MYC-family:MAX dimer:
every occupied E-box here withholds one from the MIR9-3 locus of
l05_mir93_locus, the NCL intron, the ODC1 E-box and the CDC25A
element, which draw the same pool. Behind it, free MAX is shared with
MNT, so a large MAPKAPK5 cohort also shifts the MNT-MAX repression of
l04_mnt. On the output side the extra active MK5 is drawn by HSPB1
marking, FOXO3 marking and the ERK3 and ERK4 complexes together, so
those compete for it.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for one dimer per E-box, as the other MYC-family target
elements in this cell use. The l04_mnt completion share per occupied
element and its message decay. The 0.001 U synthetic locus weight of
l04_nkx28 and l05_mir93_locus. The 0.001 U message midpoint and the
fractional induction law used for NQO1 in l07_chd6, for CDK5R1 and
for TPH1.

Assumed. One dimer per E-box, with MAX as the partner because that is
the MYC-family dimer this cell already forms; the event names no
partner. The 0.1 U/T ceiling gives at most 1 U active MK5 against the
kinase's existing 0.1/T loss, illustrative. The supply absorbs MK5
translation, its ERK3- and ERK4-dependent activation and any
inactivation that the 0.1/T loss does not already cover, which is
what l12_mk5 means by an active cytosolic cohort; so this file raises
the amount of already-active kinase rather than resolving activation,
and resolving it would be the replacement. The DNA damage input that
Kress uses to lower Myc, and the colorectal context itself, are not
represented.

Conditional on a cell with the MYC-family cohort: the E-box is
present, but the dimer needs competent MYC or MYCN and free MAX, both
starting where l05_mir93_locus and l04_mnt put them, so nothing
templates by default. Compare active MK5, HSPB1 Ser82, nuclear
pSer215 FOXO3, MIR34B/C primary RNA and the MYC message with and
without a MYC-family pulse, and watch the MIR9-3 locus for the dimer
the E-box takes. Count one dimer and one element per occupied state.
MK5 keeps one supply and one loss. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l12_mk5 as kinase, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_mir93_locus import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Mapkapk5Element(PromoterBinding):
    source = (
        "R-HSA-5687115, PMID 21329882: expression of MK5 is directly "
        "activated by Myc. One MYC-family:MAX dimer per E-box. Borrow the "
        "l04_nkx28 open-dependent 1/(U T) capture and 2 T residence that the "
        "other MYC-family target elements in this cell use. No constant is "
        "reported for this promoter."
    )


class Mapkapk5Output(MNTTemplate):
    source = (
        "PMID 21329882, direction only, and a Reactome black box. Borrow the "
        "l04_mnt completion share per occupied element. No measured rate or "
        "fold at this promoter."
    )


class Mapkapk5Supply(Component):
    source = (
        "Scale the one existing l12_mk5 effective supply of active cytosolic "
        "MK5. Borrow the 0.001 U message midpoint used for NQO1, CDK5R1 and "
        "TPH1. At most 0.1 U active kinase/T, which against the existing "
        "0.1/T loss caps the pool near 1 U. Translation and the ERK3- and "
        "ERK4-dependent activation are absorbed here, not resolved."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, occupied = element = tuple(cell.stock(nucleus, key, U) for key in (
    "mapkapk5_ebox_vacant", "mapkapk5_ebox_myc_max",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "mapkapk5_message", "mapkapk5_inactive_message",
))
supply, = (p for p in kinase.parts if isinstance(p, pt.Synthesis) and p.protein.key == kinase.mk5.key)
# The MYC-family:MAX dimer keeps its one policy in l05_mir93_locus and free
# MAX its one in l04_mnt. Each stock declared here is drawn by a single
# component, and no other control acts on the MK5 supply.
parts: tuple[Component, ...] = (
    Mapkapk5Element(free=dimer, vacant=vacant, bound=occupied, opened=ac.opened,
                    closed=ac.closed).named("l07b_mapkapk5_myc_binding"),
    Mapkapk5Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=occupied, message=message).named("l07b_mapkapk5_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_mapkapk5_message_decay"),
    Mapkapk5Supply(message=message, supply=supply.produce).named("l07b_mapkapk5_induced_supply"),
)
# One synthetic locus weight; the dimer is what is conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (occupied, *cytosolic)},
}
