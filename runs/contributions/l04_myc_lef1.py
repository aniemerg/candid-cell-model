"""LEF1 with nuclear beta-catenin occupies the shared MYC slot.

Reactome R-HSA-4411367 (release 99, nucleoplasm): TCF7L1, TCF7L2 or
LEF1 with CTNNB1 binds the MYC gene. He et al. 1998 (Science
281:1509, PMID 9727977): MYC is a target of the beta-catenin/TCF
pathway through TCF sites in its promoter, shown in colorectal cell
lines. Only the direct promoter contact is transferred, to a normal
WNT-responsive cell. The other event references (PMID 18772112,
18593890, 19571879) were not read. No rate or occupancy is taken.

Already present. TCF7L2 with beta-catenin and TBL forms the paired
MYC enhancer contact (l07_tcf7l2_myc), and TCF7L1 takes WNT sites
from it as a repressor (l04_tcf7l1_wnt). LEF1 with nuclear
beta-catenin so far occupied only the MITF promoter (l05_lef1). The
MYC gene is one 0.001 U slot (l12_ncoa5) also used by ESR1:NCOA5,
the NOTCH1 ternary and RUNX1T1. This file adds the LEF1 alternative.

Model. One LEF1 and one nuclear beta-catenin bind a vacant MYC slot
together, as at MITF, and return on release. The occupied slot
templates MYC message into the HuR-accessible pool.

What limits. The slot is the limiting partner at 0.001 U. Among the
proteins, nuclear beta-catenin is the contested one: TBL-recruited
TCF7L2 sites, the MITF promoter, RUNX3, SOX17, CBY1 export and
SCF-KDM2A tagging draw the same pool, so their demand lowers MYC
output by this route. A held slot excludes the Wnt loop, estrogen
and NOTCH contacts for its residence. Downstream the extra message
feeds MYC translation, MYC:MAX sites and FBXW7 loss. Count each
occupied slot once in LEF1, beta-catenin and slot totals.

Assumed. The MITF contact values and the slot's existing output
weight. No TLE or TBL step is added for LEF1 here. LEF1 defaults to
zero, so the route is silent until it is supplied. No tested
behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l05_lef1 import LefRecruitment, lef
from runs.contributions.l09_kdm2a import client as beta
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ncoa5 import MycOutput, message, vacant
from runs.nuclear_inventory import cell, nucleus


class LefMycContact(LefRecruitment):
    source = (
        "R-HSA-4411367, PMID 9727977. One LEF1 and one beta-catenin per "
        "MYC slot. Borrow the l05_lef1 MITF values: 1/(U² T) joint "
        "encounter and 2 T residence. Leaving returns both proteins."
    )


class LefMycOutput(MycOutput):
    source = (
        "PMID 9727977, direction only. Keep the l12_ncoa5 slot weight "
        "and its rapid export to the HuR-accessible MYC message pool."
    )


occupied = cell.stock(nucleus, "myc_slot_lef1_ctnnb1", U)
# LEF1, nuclear beta-catenin and the slot keep their one policy each,
# in l05_lef1, l08_cby1 and l07_tcf7l2_myc. Only release draws the
# occupied state.
parts: tuple[Component, ...] = (
    LefMycContact(lef=lef, beta=beta, site=vacant, occupied=occupied).named("l04_myc_lef1_contact"),
    # The occupied slot is drawn by its own release here and by the TLE1
    # exchange of l07_myc_tle1, so its one policy sits here.
    Access(pool=occupied).named("l04_myc_lef1_slot_access"),
    LefMycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=occupied, message=message).named("l04_myc_lef1_output"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
