"""Q6NVU6 UFSP1. Mature the UFM1 precursor and reopen autoinhibited UFC1.

PMID 35926457 (Millrine et al. 2022, Cell Rep; human knockout cells and
purified proteins) and PMID 35525273 (Liang et al. 2022, J Biol Chem):
the active human UFSP1
is a longer cytosolic protein made from an upstream near-cognate start.
It cleaves the C-terminal Ser-Cys from pro-UFM1 and removes UFM1 from
UFC1 Lys122, a modification that accumulates and dampens UFMylation in
its absence. It does not release UFM1 from RPL26, which stays with
l06_ufsp2. Mature UFM1 persists in cells lacking either protease and
disappears only without both, so ER-anchored UFSP2 is a second, weaker
maturation route here.

l09_ufc1 started mature UFM1 as an optional pulse with no source. Supply
the precursor, mature it into that same free pool and let the charged E2
lock itself slowly. Compare 60S modification and spare 60S return with
UFSP1 supply stopped, with UFSP2 removed, or with both.

UFM1 is counted once in each of precursor, free, E1-loaded, E2-charged,
Lys122-locked and ribosome-bound forms. UFC1 is counted once in free,
charged and locked forms. The released dipeptide is not tracked.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_ufsp2 import active as ufsp2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ufc1 import charged, ufc1, ufm1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrecursorProcessing(Component):
    source = (
        "PMID 35926457: UFSP1 or UFSP2 alone sustains mature UFM1, loss of "
        "both abolishes it. No turnover number is converted to U and T. "
        "Assumed: unsaturated precursor, linear in each enzyme, 1/(U T) for "
        "soluble UFSP1 as for l06_ufsp2 cleavage, and one quarter of that "
        "for UFSP2 because its ER anchoring limits access to a soluble "
        "substrate. The quarter is a placeholder for an unmeasured ratio. "
        "Both enzymes are read and retained."
    )
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    anchored_activity = parameter(0.25 / (U * T), nonnegative=True)
    by_ufsp1 = flow(source=precursor, target=mature,
                    rate=activity * soluble * precursor, publish_total=True)
    by_ufsp2 = flow(source=precursor, target=mature,
                    rate=anchored_activity * anchored * precursor, publish_total=True)


class E2Autoinhibition(Component):
    source = (
        "PMID 35926457: UFSP1 cleaves a potential autoinhibitory UFM1 "
        "modification on UFC1. Lys122 as its site is recalled from the "
        "paper, not from the abstract. The paper identifies the form and "
        "its removal, not the transfer route or a rate. Assumed: the isopeptide "
        "arises from the UFC1 thioester at 0.05/T, slow against the 1 T "
        "ligase step, and the locked E2 neither charges nor transfers. "
        "Removal at 1/(U T) returns one free UFC1 and one free UFM1 and "
        "retains UFSP1. Water is buffered."
    )
    charged: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    drift = parameter(0.05 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    lock = flow(source=charged, target=locked, rate=drift * charged, publish_total=True)
    unlock = cycle(
        rate=activity * enzyme * locked,
        per_cycle=[spend(1, locked), form(1, e2), form(1, modifier)],
        publish_extent=True,
    )


precursor = cell.stock(cytosol, "pro_ufm1", U)
ufsp1 = cell.stock(cytosol, "active_ufsp1", U)
locked = cell.stock(cytosol, "ufc1_k122_ufm1", U)
parts: tuple[Component, ...] = (
    PrecursorProcessing(precursor=precursor, mature=ufm1, soluble=ufsp1,
                        anchored=ufsp2).named("l06_ufm1_maturation"),
    E2Autoinhibition(charged=charged, locked=locked, enzyme=ufsp1, e2=ufc1,
                     modifier=ufm1).named("l06_ufc1_autoinhibition"),
    # No Translation makes UFM1 or UFSP1. All four rates below are assumed.
    synthesis(
        precursor, 0.05 * U / T,
        source="Assumed pro-UFM1 supply. With the 0.05/T losses precursor plus free UFM1 settles near 1 U.",
    ),
    degradation(precursor, 0.05 / T, source="Assumed 20 T lifetime of unprocessed precursor."),
    # l09_ufc1 owns the free pool and now publishes its policy. This is the
    # only loss of mature UFM1. Conjugated and loaded forms are protected.
    degradation(ufm1, 0.05 / T, source="Assumed 20 T lifetime of free mature UFM1."),
    synthesis(
        ufsp1, 0.1 * U / T,
        source=(
            "Assumed supply of the active long form at 1 U, as for UFSP2. "
            "Absorbs inefficient initiation at the near-cognate codon "
            "(PMID 35525273)."
        ),
    ),
    degradation(ufsp1, 0.1 / T, source="Borrow the 10 T lifetime used for UFC1 and UFSP2."),
    Access(pool=precursor).named("pro_ufm1_access"),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, ufsp1: 1 * U, locked: 0 * U}
