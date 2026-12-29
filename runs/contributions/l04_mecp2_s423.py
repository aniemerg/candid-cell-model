"""Active CaMKIV phosphorylates promoter-bound MeCP2 on Ser423 and BDNF output resumes.

Reactome R-HSA-9006992 (release 99, nucleoplasm): MECP2 is
phosphorylated at S423 (Ser421 in mouse) with ATP by active CaMKIV,
listed with CaMKII. Zhou et al. 2006 (Neuron 52:255, PMID 17046689),
rodent neurons and brain: neuronal activity and calcium influx
induce Ser421 phosphorylation through a CaMKII-dependent mechanism,
selectively in brain, and the mark controls the ability of MeCP2 to
regulate activity-dependent Bdnf transcription. Tao et al. 2009
(PNAS 106:4882, PMID 19225110): calcium influx removes the Ser80
mark as the Ser421 mark appears. Abstracts only. No rate or
stoichiometry of the mark is taken.

Already present. MeCP2 on the methylated BDNF promoter keeps it
from templating (l07_mecp2). Active CaMKIV follows calcium through
CaMKK2 (l01_camk4) and already marks bound MeCP2 on Thr308
(l04_mecp2_t308). HIPK2 marks free MeCP2 on Ser80 (l04_mecp2_s80).

Model. Active CaMKIV transfers one phosphate from ATP to MeCP2
bound at the BDNF promoter. The marked promoter state templates
BDNF message with the weight of a free promoter. Marked MeCP2
leaves with the plain 2 T residence and is reset, on or off the
promoter, by one first-order step that releases the phosphate.

What distinguishes the changed form. BDNF message now rises with
calcium while MeCP2 still occupies the promoter, and the message
feeds translation, TrkB and S6 marking (l05_bdnf_s6). A marked
promoter state is outside SIN3A docking and SMRT-HDAC3 capture, so
those corepressor contacts fall with CaMKIV activity. Sum plain,
Ser80, Ser423, Thr308 and held forms for MeCP2 and count the
promoter once across its states.

Assumed. CaMKIV is taken as the event's catalyst. Nuclear CaMKII
has no stock and is unknown, not zero. Whether the mark releases
MeCP2 or changes its partners is unresolved, so relief of
repression in place with unchanged residence is used. Only the
BDNF promoter cohort is marked. Other methylated sites would add
states with no distinguishing consequence here. The reset absorbs
an unidentified phosphatase. The hepatocyte half-life in the
packet (PMID 29449567) has no hours-to-T mapping and is not used.
No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_mecp2 as m, transcription as tx
from runs.contributions.l01_camk4 import kinase as camk4
from runs.contributions.l04_mecp2_s80 import SerineTransfer
from runs.contributions.l04_mecp2_t308 import MarkedDeparture, MarkReset
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class ActivityTransfer(SerineTransfer):
    source = (
        "R-HSA-9006992, PMID 17046689. Active CaMKIV, promoter-bound "
        "MeCP2 and ATP drive the transfer. Borrow the 0.25/(U² T) kinase "
        "substrate scale used for Thr308. The kinase is retained."
    )


class PermissiveTemplate(m.BdnfTemplate):
    source = (
        "PMID 17046689, direction only. Assume a promoter holding "
        "Ser423-marked MeCP2 takes the same Pol II share as a free "
        "promoter. No fold induction is taken."
    )


class MarkedExit(MarkedDeparture):
    source = (
        "Assume the mark leaves DNA residence at the l07_mecp2 2 T. The "
        "promoter returns to its pool and marked MeCP2 to the free "
        "marked pool."
    )


class ActivityReset(MarkReset):
    source = (
        "Assumed first-order removal at 0.25/T, a 4 T mark lifetime, "
        "absorbing an unidentified phosphatase. One phosphate per reset."
    )


at_bdnf, mobile = states = tuple(cell.stock(nucleus, key, U) for key in (
    "bdnf_mecp2_ps423", "free_mecp2_ps423",
))
parts: tuple[Component, ...] = (
    ActivityTransfer(kinase=camk4, reader=m.repressed, marked=at_bdnf, atp=atp_c,
                     adp=adp_c).named("l04_mecp2_s423_transfer"),
    PermissiveTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=at_bdnf, message=m.message).named("l04_mecp2_s423_bdnf_output"),
    MarkedExit(marked=at_bdnf, site=m.promoter, mobile=mobile).named("l04_mecp2_s423_departure"),
    ActivityReset(marked=at_bdnf, plain=m.repressed, phosphate=phosphate_c).named("l04_mecp2_s423_bound_reset"),
    ActivityReset(marked=mobile, plain=m.mecp2, phosphate=phosphate_c).named("l04_mecp2_s423_free_reset"),
    # Departure and reset both draw the marked promoter state, owned here.
    # Plain promoter-bound MeCP2 keeps its policy in l07_mecp2.
    RemodelerAccess(pool=at_bdnf).named("l04_mecp2_s423_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
