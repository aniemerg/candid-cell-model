"""Mitotic CDK1 marks LBR at Ser71 and takes it off its chromatin partner.

Reactome R-HSA-9624800. Cyclin B1 or B2 with T161-phosphorylated
CDK1 phosphorylates the nucleoplasmic N-terminal domain of LBR at
S71, the major site, and S86. PMID 21795390, live HeLa cells: CDK1
activity prevents premature envelope assembly, phosphorylation of
LBR contributes, and the phosphorylated protein binds chromatin less.
Reversal on mitotic exit is proposed there. The phosphatase is not
identified.

Enzyme and form. Use the nuclear cyclin B1-CDK1 pair of l04_rnmt_t77.
Its Tyr15-phosphorylated form is a separate stock in l06_wee1 and is
inactive here, so WEE1 and CDC25C reach LBR through the pair. The
substrate is the optional inner-membrane LBR cohort of l06_lbr.

What distinguishes the changed form. Marked LBR is not captured by
MeCP2, the cell's one chromatin-linked LBR partner (l04_mecp2_lbr),
so MeCP2 stays available to its methylated sites while the kinase
is active. The membrane sterol reductase domain is untouched, so
marked LBR keeps reducing the shared triene. Its importin beta
contact (R-HSA-9624798) is left to that event.

Supply LBR and 0 or 1 U mitotic pair, then add WEE1. Follow marked
LBR, MeCP2 pairing and ATP use. Free, MeCP2-paired and marked LBR
sum to the cohort. One ATP to ADP per mark and one phosphate per
removal. Only S71 is counted. Implemented from the equations. No
run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_tm7sf2 import diene, nadp, nadph, triene
from runs.contributions.l04_rnmt_t77 import pair
from runs.contributions.l06_lbr import EnvelopeReduction, active
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class LbrMitoticMark(Component):
    source = (
        "R-HSA-9624800, PMID 21795390. No rate was measured. Borrow the "
        "1/(U U T) unit-pool modification that l04_rnmt_t77 uses for the "
        "same kinase, with its rapid nuclear ATP exchange. The kinase is "
        "read and retained. Removal lumps an unidentified phosphatase at "
        "an assumed 0.5/T, so marks follow kinase activity within a few "
        "T. Assume the mark and MeCP2 capture are exclusive, from the "
        "reported loss of chromatin binding. An upper bound, since the "
        "effect on MeCP2 itself was not tested."
    )
    kinase: Stock = reads_amount(U)
    lbr: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * lbr * atp,
                 per_cycle=[move(1, lbr, marked), move(1, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, lbr), form(1, phosphate)], publish_extent=True)


class MarkedReduction(EnvelopeReduction):
    source = (
        "Q14739 RHEA:18563. S71 lies in the N-terminal domain, away from "
        "the membrane reductase. Assume unchanged 1/(U U T) activity, as "
        "l04_mecp2_lbr does for the paired form. The enzyme is retained."
    )


marked = cell.stock(nucleus, "inner_membrane_lbr_ps71", U)
# Free LBR keeps its one sharing policy in l06_lbr. Marked LBR has one
# draw, its removal, and is exempt from the free-form loss over a mitosis.
parts: tuple[Component, ...] = (
    LbrMitoticMark(kinase=pair, lbr=active, marked=marked, atp=atp_c, adp=adp_c,
                   phosphate=phosphate_c).named("l10_lbr_s71_cdk1_mark"),
    MarkedReduction(enzyme=marked, substrate=triene, product=diene, donor=nadph,
                    spent=nadp).named("l10_lbr_s71_reduction"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
