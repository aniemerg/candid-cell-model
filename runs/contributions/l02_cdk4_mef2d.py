"""OPR-P11802-Q14814. Cyclin D1-CDK4 marks MEF2D for destruction, so
the SLC2A4 promoter loses its activator.

PMID 25733682 (Di Giorgio et al. 2015, Mol Cell Biol) is the step
behind the negative edge: the cell cycle machinery controls MEF2
stability, and that control contributes to CDKN1A downregulation and
entry into S phase. PMID 21902831 is a PhosphoSite-style record of
the modification. So the effect on MEF2D is phosphorylation followed
by loss, not inhibition in place.

Coded here: the active cyclin D1-CDK4 of l05_ubtf phosphorylates a
free MEF2D binding unit of l12_mef2d with one ATP, giving a marked
form that cannot occupy DNA and is lost first order. The kinase is
retained, as it is for its own G1 template step.

What changes downstream of MEF2D: the free units are what occupy the
SLC2A4 promoter in l12_mef2d, the promoter this cell reads for GLUT4
transcription, so CDK4 activity lowers that occupancy. The free pool
keeps its own supply and loss with its owner; the marked form is
declared here and carries the loss this record reports, which is a
second route out of MEF2D rather than a duplicate of the first. The
free pool gained a second consumer, so its one allocation policy is
added in its owner's file.

Not coded: CDKN1A, the target the paper follows, which this cell does
not have as a MEF2 target, so the S-phase consequence it draws cannot
be shown here; and the identity of the marked residues, which the
record gives but this cell does not resolve on MEF2D. Assumed: the
l05_ubtf kinase coefficient of 1/(U^2 T) unchanged, one phosphate per
unit, and a 10 T lifetime for the marked form, twice as fast as the
free pool's assumed loss, standing for the destabilization reported
without a measured rate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount,
)
from runs.contributions.l05_ubtf import active
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_mef2d import factor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class StabilityControl(Component):
    source = (
        "PMID 25733682 cell-cycle control of MEF2 stability. Borrow the "
        "l05_ubtf cyclin D1-CDK4 coefficient of 1/(U\u00b2 T) at unit kinase, "
        "substrate and ATP, with one phosphate per binding unit and the "
        "kinase retained. No rate was measured for this substrate."
    )
    kinase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * factor * atp,
                 per_cycle=[move(1, factor, marked), move(1, atp, adp)],
                 publish_extent=True)


marked = cell.stock(nucleus, "cdk4_marked_mef2d", U)
parts: tuple[Component, ...] = (
    StabilityControl(kinase=active, factor=factor, marked=marked,
                     atp=atp_c, adp=adp_c).named("l02_cdk4_mef2d_marking"),
    degradation(marked, 0.1 / T, source="Assume a 10 T lifetime for the marked form. Not measured."),
)
# The marked form counts one MEF2D binding unit and one phosphate until
# it is lost. Vary active CDK4 at matched MEF2D and compare promoter
# occupancy and the marked pool.
start: dict[Stock, Quantity] = {marked: 0 * U}
