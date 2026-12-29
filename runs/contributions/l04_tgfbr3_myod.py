"""MyoD on an E-box gives betaglycan its transcript.

Reactome R-HSA-9860169 (release 99, nucleoplasm): MyoD binds the
TGFBR3 gene promoter, with MYF5, MYF6, MYOG and TCF12 listed as
alternatives or partners. Measured:
- Lopez-Casillas et al. 2003 (J Biol Chem 278:382, PMID 12399463):
  betaglycan expression is transcriptionally up-regulated during
  skeletal muscle differentiation; the murine betaglycan gene
  promoter was cloned and is modulated by MyoD.
- Ramirez-Vidal et al. 2023 (Dev Dyn 252:1174, PMID 37222488):
  betaglycan promoter activity is differentially regulated during
  myogenesis in zebrafish somites, the same direction in another
  organism.
Neither abstract gives an element position, an occupancy, a fold
change or a rate for the human promoter.

Betaglycan had no transcript source. l06_tgfbr3 carries the TGFBR3
message through SEC61 entry and COPII export to the Golgi, with let-7a
holding it, and l04_tgfbr3_mir23 adds the miR-23b and miR-27b capture;
all of that ran on a supplied message cohort. This element gives it a
source, so the guides now compete with transcription rather than only
with each other.

Reused stocks, nothing new. The activator is the competent MyoD dimer
of l05_mir206, which MyoD and HEB form in l12_myod1, which the miR-206
promoter and the CDK4 hold of l12b_cdk4_myod1 also draw on, and which
gains its one allocation policy in its owner's file with this change.
The message and its whole downstream route stay with l06_tgfbr3.

Model, for an optional myogenic context. Supply 0.001 U of E-box
equivalents, the background locus weight, inert without the dimer. One
dimer takes an E-box with the open-chromatin gate and the occupied
element takes the l04_mnt completion share, writing the existing
message.

What changes, and what limits. The dimer limits: it exists only where
MyoD and HEB are both supplied, and ID4 competes for that HEB in
l04_id4_egr2, so an ID4 pulse now lowers betaglycan as well as the
other E-box genes. Each E-box occupied is one dimer withheld from the
miR-206 promoter, so miR-206 and betaglycan compete for it, and CDK4
holding the dimer lowers both. Downstream, more message means more
chains through SEC61 and COPII and more betaglycan at the Golgi, while
let-7a, miR-23b and miR-27b take a share of the same message. Sum the
vacant and occupied E-box.

Assumed. One dimer per E-box, the open-dependent 1/(U T) encounter and
2 T residence used for other promoters, and the l04_mnt completion
share: the regulation is measured in mouse and zebrafish promoters,
these values are not measured anywhere. The human promoter is taken to
behave as the murine one, which is the transfer this module makes.
MYF5, MYF6 and MYOG, the listed alternatives, have no pools, and the
retinoic acid arm of PMID 12399463 is not represented: both unknown
here, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_tgfbr3 as receptor, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_mir206 import myod
from runs.nuclear_inventory import cell, nucleus


class MyodEbox(PromoterBinding):
    source = (
        "R-HSA-9860169; PMID 12399463: the betaglycan promoter is "
        "modulated by MyoD. One competent dimer per E-box. Borrow the "
        "open-dependent 1/(U T) encounter and 2 T residence used for "
        "other promoters. No measured affinity."
    )


class Tgfbr3Output(MNTTemplate):
    source = (
        "PMIDs 12399463 and 37222488, direction only: betaglycan is "
        "transcriptionally up-regulated during myogenesis. The occupied "
        "E-box takes the l04_mnt completion share, with processing and "
        "export implicit."
    )


vacant, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "tgfbr3_ebox_vacant", "tgfbr3_ebox_myod_dimer",
))
# The competent MyoD dimer gains a further draw here, so its one policy
# is added in its owner's file, l05_mir206. The TGFBR3 message keeps
# its own policy and its whole route in l06_tgfbr3; this module only
# adds to it. Both element states have one draw each.
parts: tuple[Component, ...] = (
    MyodEbox(free=myod, vacant=vacant, bound=occupied, opened=ac.opened,
             closed=ac.closed).named("l04_tgfbr3_myod_binding"),
    Tgfbr3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=occupied, message=receptor.message).named("l04_tgfbr3_myod_output"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U}
