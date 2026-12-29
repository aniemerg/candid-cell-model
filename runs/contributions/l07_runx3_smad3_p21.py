"""RUNX3 joins the SMAD3:SMAD4 trimer and takes the CDKN1A slot.

R-HSA-8878143, with R-HSA-8878186 and R-HSA-8878178 for the
promoter and its output. PMID 16135801 (stomach epithelial cells)
found RUNX3 required for TGF-beta-dependent induction of
endogenous p21, synergy of RUNX3 with SMADs on the p21 promoter,
and loss of both with RUNX3 R122C. PMID 10531362 supports RUNX
contacts with receptor-activated SMADs. The abstract gives no
affinity, binding-site count or fold change.

Use the existing 2:1 SMAD3:SMAD4 trimer and available nuclear
RUNX3. Assume one RUNX3 per trimer, a 1 T encounter at unit
partners and 2 T residence. Only the joint complex is productive
here, the simplest reading of the synergy. RUNX3 alone on this
promoter is not modeled, unknown and not zero. The complex takes
the shared conditional CDKN1A slot beside p53, TAp63, FOXO3 and
FOXO3:SMAD, as an allocation limit without claiming steric
overlap, and feeds the existing p21 message and translation.

RUNX3 starts absent, so it is the limiting partner unless
supplied. Once it is present the trimer limits. RUNX3 is drawn by
SMURF tagging, the NICD1 and TCF7L2 captures and p300 acetylation.
The trimer is drawn by SERPINE1, FOXO3, MEN1, Sp1 and the p107
repressor. Compare a TGFBR1 pulse with RUNX3 present and absent.
Each complex keeps one RUNX3, two SMAD3 with four phosphates and
one SMAD4, on or off the template. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p, transcription as tx
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l09_runx3 import client as runx3
from runs.nuclear_inventory import cell, nucleus


class Runx3SmadContact(SkaPairing):
    source = (
        "PMID 16135801 and PMID 10531362 for the complex only. Assume 1 T encounter "
        "at unit partners and 2 T residence. The trimer and RUNX3 return intact."
    )


class Runx3SmadSite(p.P21Site):
    source = "PMID 16135801 for the joint requirement. Borrow open-dependent 1/(U T) binding and 2 T residence."


class Runx3SmadOutput(p.P21Output):
    source = "PMID 16135801 for direction. One mature CDKN1A RNA per allocated completion."


complex_ = cell.stock(nucleus, "runx3_smad3_smad4_trimer", U)
occupied = cell.stock(nucleus, "cdkn1a_runx3_smad3_smad4", U)
# Free RUNX3, the trimer and the vacant slot keep their one policy each
# with their owners. The complex is drawn by separation and by the slot.
parts: tuple[Component, ...] = (
    Runx3SmadContact(first=trimer, second=runx3, pair=complex_).named("l07_runx3_smad3_contact"),
    RemodelerAccess(pool=complex_).named("l07_runx3_smad3_access"),
    Runx3SmadSite(free=complex_, vacant=p.vacant, bound=occupied, opened=ac.opened,
                  closed=ac.closed).named("l07_cdkn1a_runx3_smad3_contact"),
    Runx3SmadOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=occupied, message=p.message).named("l07_cdkn1a_runx3_smad3_output"),
)
start: dict[Stock, Quantity] = {complex_: 0 * U, occupied: 0 * U}
