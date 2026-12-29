"""Write the Ser5 mark on the RNA Pol II CTD with the CDK7 module, and let
the SCAF readers see a real dual-marked cohort instead of an assumed half.

Reactome R-HSA-77071 "Phosphorylation (Ser5) of RNA pol II CTD" (human
release 99, in R-HSA-77075 RNA Pol II CTD phosphorylation and interaction
with CE). The catalyst group is the TFIIH kinase module, CDK7 with cyclin
H (CCNH, P51946) and MNAT1 (P51948), acting on the CTD of the polymerase
with TFIIF (GTF2F1, GTF2F2) in the initiation complex.

Context. PMID 19941815 (Buratowski, Mol Cell 2009) is a review of
progression through the CTD cycle: Ser5 is marked at initiation by the
TFIIH kinase and read by the capping machinery, then declines as Ser2
rises along the gene, so elongating polymerase carries both marks over an
early window. That review is the reason the mark is placed here as a
label cohort rather than as a separate polymerase species. No rate
constant is taken from it; every constant below is borrowed or assumed.

Why this pool is separate from the other CAK here. l02_cdk4_release
already holds active_free_cdk7_cyclin_h_mat1, which its own note calls
the non-TFIIH CAK: the free CDK7:cyclin H:MAT1 trimer that activates
CDK4 and the other cell-cycle kinases. The module here is the
TFIIH-associated kinase module, the form that reaches the CTD in the
initiation complex, so the two are deliberately distinct pools of the
same three proteins and must not be summed as one abundance. If a later
author resolves exchange between the free trimer and the TFIIH-bound
form, that exchange is the thing to add, and these two pools become its
two ends.

Abundance. The queue supplies primary human hepatocyte copy numbers for
the module's partners (Niu et al., PMID 35579278, estimated median of
three: CCNH 3.65e4 copies per cell, with GTF2F1 2.01e4, GTF2F2 8.05e4 and
POLR2C 1.07e5) and a hepatocyte half-life for POLR2B (Mathieson et al.,
PMID 29449567: 51.8 and 49.1 h). Neither is converted here: turning
copies into U needs a ploidy, a nuclear volume and an active fraction
that this cell has not fixed, and the POLR2B half-life belongs to the
polymerase, which already has its own handling, not to this kinase. The
1 U active module and its 10 T lifetime are the illustrative CDK13 scales
of l07_cdk13, recorded as borrowed, with the measured numbers kept beside
them for whoever fixes the mapping.

Molecular form, and the two approximations in it. U counts labels, as in
l07_cdk13 and l07_padi2: a mark neither copies nor spends a polymerase.
The cohort is carried on the productive pool, not the paused one, because
that is the stage at which this cell's readers act and because the Ser5
mark survives promoter escape; the initiation-stage cohort and the
hand-off between stages are not resolved, which is the first
approximation. The second is compartmental: the cell has no nuclear
adenylate pool, so the cytosolic ATP and ADP of l10_exchange stand in, as
l09_smad_linker already does for the mediator kinase.

Material. One ATP becomes ADP per mark written, and one phosphate returns
to the shared cytosolic pool of l10_nak when a mark is cleared, so the
whole cycle is one ATP to ADP plus phosphate and no phosphate appears
from nowhere. Clearance happens at the polymerase recycle rate of
runs.accessibility, which lumps the Ser5 phosphatases this cell does not
have (RPAP2 and SSU72 have no stock: unknown, not zero) with loss of the
tail from the tracked cohort at exit.

What the changed form does. SCAF4 and SCAF8 in l04_scaf8 recognise tails
carrying both Ser2P and Ser5P. That module had the Ser2P cohort of
l07_cdk13 but no Ser5P, so it multiplied by an assumed constant 0.5 to
guess the dual-marked subset. This file replaces that constant with
`dual_marked`, the independent-marks estimate from the two real cohorts
and the productive pool, so SCAF occupancy, SCAF4 and SCAF8 competition
and the DNAJC12 proximal and distal end choice now respond to CDK7 and to
CDK13 instead of to a fixed fraction. Independence of the two marks on a
tail is itself an assumption and the obvious thing to replace once a
jointly measured cohort exists. Capping enzyme recruitment, the other
half of the Reactome pathway, has no machinery in this cell and is left
out rather than guessed.

Compare matched runs across a CDK7 pulse at fixed CDK13, following
productive_ctd_cdk7_ser5p, scaf8_dual_ctd, scaf4_dual_ctd and the
DNAJC12 end counts. Illustrative, not a prediction. Implemented and
parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, function, move, parameter, reads_amount, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l09_turnover as p
from runs.contributions.l07_cdk13 import unlabelled
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


@function(units_of="ser2")
def dual_marked(ser2: Quantity, ser5: Quantity, productive: Quantity) -> Quantity:
    """Tails expected to carry both marks if the two are placed independently."""
    return ser2 * ser5 / productive if productive.value > 0 else 0 * U


class CtdSerFive(Component):
    source = (
        "PMID 19941815 for the TFIIH kinase placing Ser5 at initiation. "
        "Borrow the l07_cdk13 labelling scale, 0.5/(U T) at unit kinase, "
        "competing with the same 0.5/T exit, and its clearance at the "
        "polymerase recycle rate. Assume every productive polymerase has "
        "an eligible repeat, unlike the Ser7-primed half CDK13 needs, and "
        "first order in ATP as a lumped low-donor term that leaves the "
        "rate unchanged at 1 U. Nuclear ATP and ADP are the cytosolic "
        "pools by approximation; TFIIF and the initiation complex are "
        "permissive and not read."
    )
    kinase: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    labelled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    eligible = parameter(1, within=(0, 1))
    activity = parameter(0.5 / (U * T), nonnegative=True)
    mark = cycle(
        rate=activity * kinase * unlabelled.of(eligible * productive, labelled) * atp / (1 * U),
        per_cycle=[form(1, labelled), move(1, atp, adp)], publish_extent=True,
    )
    clear = cycle(
        rate=ac.elongation.turnover * labelled,
        per_cycle=[spend(1, labelled), form(1, pi)], publish_extent=True,
    )


cak = cell.stock(nucleus, "active_cdk7_ccnh_mnat1", U)
labelled = cell.stock(nucleus, "productive_ctd_cdk7_ser5p", U)
# The productive polymerase pool, the adenylates and the phosphate pool
# each keep the one policy published with their owners. The kinase is
# drawn only by its own loss. The label cohort is drawn by its clearance
# and by capping enzyme docking in l04b_rngtt_cap, so its one policy is
# published here with the declaration.
parts: tuple[Component, ...] = (
    CtdSerFive(kinase=cak, productive=ac.productive, labelled=labelled,
               atp=atp_c, adp=adp_c, pi=phosphate_c).named("l04b_ctd_ser5_marking"),
    p.Access(pool=labelled).named("l04b_ctd_ser5p_access"),
    pt.synthesis(cak, 0.1 * U / T, source="Borrow the l07_cdk13 assumption that assembly replaces losses."),
    pt.degradation(cak, 0.1 / T, source="Borrow the synthetic 10 T active lifetime of l07_cdk13."),
)
start: dict[Stock, Quantity] = {cak: 1 * U, labelled: 0 * U}
