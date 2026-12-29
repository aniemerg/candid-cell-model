"""Tyrosine-phosphorylated YAP1 silences the RUNX2-bound BGLAP promoter.

Reactome R-HSA-8877922 (release 99): BGLAP gene expression is
stimulated by RUNX2, WWTR1 and RB1 and inhibited by AR, YAP1 and
ZNF521. The RUNX2 and RB1 arms are already in l04_bglap_runx2_rb1.
This file adds the YAP1 arm, on the evidence the event cites for it:
- Zaidi et al. 2004 (EMBO J 23:790, PMID 14765127): tyrosine
  phosphorylation controls Runx2-mediated subnuclear targeting of
  YAP to repress transcription. The repressing species is the
  tyrosine-phosphorylated form, and Runx2 is what brings it to the
  promoter.
- Hong et al. 2005 (Science 309:1074, PMID 16099986) makes TAZ
  (WWTR1) a transcriptional modulator of mesenchymal differentiation,
  and Hesse et al. 2010 (J Cell Biol 191:1271, PMID 21173110) has
  Zfp521 attenuating Runx2 through HDAC3. Wee et al. 2002 (EMBO Rep
  3:967, PMID 12231506) concerns serine phosphorylation of RUNX2.
No occupancy, fold change or rate is taken from any of them.

Reused stocks, nothing new. The repressor is the nuclear imported
pTyr-YAP1 of l01_pdlim7, which the TEAD1 pairing there, the WBP2
contact of l07_wbp2 and the OTUD1 and SKP2 chain editing of
l09_otud1 all draw on, with its one policy in l07_wbp2. The target
is the RUNX2-occupied BGLAP promoter of l04_bglap_runx2_rb1, with
its one policy there.

Model. One pTyr-YAP1 takes one RUNX2-occupied promoter into a
silenced state and both return on release. The silenced state keeps
its RUNX2 and makes no message, so the repression acts on the RUNX2
state and leaves the RUNX2:RB1 state of that module untouched: RB1
coactivation and YAP1 repression are alternative fates of the same
occupied promoter rather than competing effects on one state.

What changes. Osteocalcin output falls with pTyr-YAP1: less BGLAP
message means less ER pro-osteocalcin, fewer chains carboxylated by
GGCX, so more reduced vitamin K and more GGCX are left for F7 and
MGP, and less matrix osteocalcin reaches collagen I, SPP1 and
apatite. Each silenced promoter also withholds one pTyr-YAP1 from
TEAD1 pairing and its targets, from WBP2 and from K63 editing, and
one RUNX2-occupied promoter from RB1 joining. Sum the vacant,
RUNX2, RUNX2:RB1 and silenced states for the promoter.

Assumed. One YAP1 per promoter with the 1/(U T) encounter and 2 T
residence of other nuclear contacts: the repression and the form are
measured, the rates are not. Treating the silenced state as wholly
unproductive is an upper bound. Runx2-dependent subnuclear targeting
is represented as a contact with the RUNX2-occupied promoter rather
than as a change of location, since the cell has no subnuclear
compartment. The AR and ZNF521 arms of the event are not added here:
androgen receptor exists as the eligible nuclear pool of l09_rnf6
but no evidence in hand places it at this promoter in that form,
ZNF521 has no stock and its HDAC3 route is unrepresented, and WWTR1
exists only inside SMAD2:SMAD4 complexes with no free pool. All
three are unknown here, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pdlim7 import inside as py_yap1
from runs.contributions.l04_bglap_runx2_rb1 import bound
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class YapRepression(NucleosomeContact):
    source = (
        "R-HSA-8877922; PMID 14765127: tyrosine-phosphorylated YAP is "
        "targeted by Runx2 and represses transcription. One YAP1 per "
        "RUNX2-occupied promoter. Assume the 1/(U T) encounter and 2 T "
        "residence of other nuclear contacts. No measured affinity."
    )


silenced = cell.stock(nucleus, "bglap_runx2_py_yap1", U)
# Nuclear pTyr-YAP1 keeps its one policy in l07_wbp2 and the
# RUNX2-occupied promoter its own in l04_bglap_runx2_rb1. The silenced
# state is drawn only by its own release.
parts: tuple[Component, ...] = (
    YapRepression(reader=py_yap1, free=bound, bound=silenced).named("l04_bglap_py_yap1_repression"),
)
start: dict[Stock, Quantity] = {silenced: 0 * U}
