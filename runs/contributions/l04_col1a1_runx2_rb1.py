"""RUNX2 and RB1 on the COL1A1 promoter feed the procollagen I pathway.

Reactome R-HSA-8985627 (release 99, nucleoplasm): RUNX2 and RB1
bind the COL1A1 gene promoter. Kern et al. 2001 (J Biol Chem
276:7101, PMID 11106645), rat, mouse and human promoters in
osteoblastic cells and transgenic mice: Cbfa1 (RUNX2) binds a
conserved OSE2 site near -1347 of Col1a1, and mutating it lowered
promoter activity two- to threefold. That is a reporter ratio, not
a rate here. Calo et al. 2010 (Nature 466:1110, PMID 20686481):
pRb binds RUNX2 and supports osteogenic commitment. The pRb contact
at promoters is from PMID 11545733, as used in
l04_bglap_runx2_rb1. Abstracts only.

Already present. COL1A1 message, its translation into ER chains
and 2:1 assembly with COL1A2 into the procollagen I set that the
prolyl and lysyl hydroxylases, FKBP10, COPII export, propeptidases
and fibril crosslinking act on (l04_tent5a onward). Its only
templates were a c-MYB-responsive cohort (l02_myb_col1a1) and
TENT5A-extended message. Nuclear RUNX2 and available RB1 as in the
BGLAP module.

Model. The OSE2 cohort is 0.001 U of promoter, inert without
RUNX2. One RUNX2 binds an accessible site and one RB1 joins it.
The RUNX2 state templates at the basal weight and the RUNX2:RB1
state at twice that, into the existing COL1A1 message.

What changes. Alpha1 chain supply now follows RUNX2 and
unphosphorylated RB1. Because a set needs two alpha1 and one
alpha2, extra alpha1 message raises set assembly only while alpha2
chains are available, and it competes for ribosomes and LARP6. The
BGLAP and COL1A1 promoters draw the same RUNX2 and RB1, so the two
osteoblast outputs rise together and share the factors. Count the
site once across its three states.

Assumed. Contact values and output weights are those of the BGLAP
module. The weak second site near -372 is not represented. RUNX2
defaults to zero, so the route is silent until it is supplied. No
tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_bglap_runx2_rb1 as bone, transcription as tx
from runs.contributions.l04_tent5a import first
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class Ose2Site(bone.RunxSite):
    source = (
        "R-HSA-8985627, PMID 11106645. One RUNX2 per OSE2 site. Borrow "
        "open chromatin gating, 1/(U T) capture and 2 T residence."
    )


class Ose2Joining(bone.CoactivatorJoining):
    source = (
        "PMID 11545733, PMID 20686481. One RB1 per RUNX2-bound site. "
        "Assume 1/(U T) contact and 2 T stay."
    )


class Ose2Output(bone.RunxOutput):
    source = "PMID 11106645, direction only. Assume the l04_mnt Pol II share for a RUNX2-bound site."


class Ose2CoactivatedOutput(bone.CoactivatedOutput):
    source = "PMID 11545733, direction only. Assume twice the basal weight for the RUNX2:RB1 site."


vacant, bound, paired = states = tuple(cell.stock(nucleus, key, U) for key in (
    "col1a1_ose2_vacant", "col1a1_ose2_runx2", "col1a1_ose2_runx2_rb1",
))
message = first[1]
parts: tuple[Component, ...] = (
    Ose2Site(free=runx2, vacant=vacant, bound=bound, opened=ac.opened,
             closed=ac.closed).named("l04_col1a1_runx2_binding"),
    Ose2Joining(scaffold=bound, partner=rb1, assembled=paired).named("l04_col1a1_runx2_rb1_joining"),
    # RUNX2 release and RB1 joining both draw the RUNX2-bound site.
    # RUNX2, RB1 and the COL1A1 message keep their owners' policies.
    RemodelerAccess(pool=bound).named("l04_col1a1_runx2_bound_access"),
    # RUNX2 alone and the soluble RUNX2:RB1 pair (l04_runx2_rb1) both
    # draw the vacant site. RB1 release and pair release both draw the
    # paired state.
    RemodelerAccess(pool=vacant).named("l04_col1a1_ose2_vacant_access"),
    RemodelerAccess(pool=paired).named("l04_col1a1_runx2_rb1_access"),
    Ose2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l04_col1a1_runx2_output"),
    Ose2CoactivatedOutput(bound=paired, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                          actb=tx.actb_available, aldh2=tx.aldh2_available,
                          rna=message).named("l04_col1a1_runx2_rb1_output"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, paired: 0 * U}
