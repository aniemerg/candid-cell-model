"""Cyclin B-CDK1 phosphorylates Myt1 back and takes it out of the active pool.

Which step uses the active form: the Myt1 docking and Thr14 marking of
cyclin B-CDK1 in l11_pkmyt1, which draws on the `er_golgi_active_pkmyt1`
pool through that module's shared-draw policy. What changes for the
partner: every unit of Myt1 moved into the phospho state leaves that pool,
so the inhibitory Thr14 route loses enzyme and the mobile, uninhibited
cyclin B-CDK1 cohort is left larger. Since that same cohort is the kinase
here, the two steps form the classic double-negative loop of mitotic entry:
Myt1 holds CDK1 down, and CDK1 that escapes takes Myt1 out. The step is
silent without an active cyclin B-CDK1 pulse, which is the cell state it is
conditional on.

Conservation across states: Myt1 is conserved. It moves between the active
pool declared by l11_pkmyt1 and the phospho pool declared here, and the
effective phosphatase returns it, so nothing is created or destroyed. The
phosphate is followed in both directions: one ATP is spent per mark and
leaves as ADP into the shared l10_exchange pools, and removal releases one
free phosphate into the shared pool of l10_nak.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * UniProtKB Q99640 (2026_04) PTM: PKMYT1 is phosphorylated by CDC2-CCNB1
    complexes on undefined serine and threonine residues, and that
    phosphorylation may inhibit the catalytic activity (PMID 10504341, PMID
    12738781). The phosphorylation by cyclin B-CDK1 is MEASURED; the
    inhibition is the entry's own hedged reading, so it is implemented as
    the annotated interpretation and not as settled fact. If it turns out
    to be neutral for catalysis, the phospho state stays and only its
    exclusion from the active pool is wrong.
  * Sites are undefined in the entry, so one effective mark stands for the
    whole set. That lumping ABSORBS site number, order and any partial
    activity between the first and last mark; a graded form would need
    sites resolved from the cited work.
  * Representing inhibition as removal from the active pool follows how
    this cell already encodes Myt1 activity: l11_pkmyt1 declares the pool
    as `er_golgi_active_pkmyt1` and drives docking from it, so leaving that
    pool is exactly the loss of catalytic availability. No second rate or
    partial-activity factor is introduced.
  * Rates: ASSUMED 1/(U^2 T) effective marking at unit kinase, substrate
    and ATP, BORROWED from the LKB1 priming scale of l05_gamma1 and
    matching the 1/T unit-input convention used for the Thr14 marking in
    l11_pkmyt1 itself, so neither arm of the loop is given an unearned
    advantage. ASSUMED effective 0.2/T removal of the mark, a 5 T dwell,
    absorbing the unassigned PP1 and PP2A activity on Myt1, which has no
    owner in this cell; when one is declared, that rate becomes
    enzyme-driven and this module should hand the step over.
  * Ownership: l11_pkmyt1 owns the active Myt1 pool, its optional supply
    pulse, its 0.1/T loss and its shared-draw policy; this module declares
    only the phospho state and adds no supply, no loss and no policy for
    anything it imports. The phospho pool therefore carries no first-order
    loss, so Myt1 held in it is protected from the owner's degradation
    while it is marked. That is an accounting simplification, not a claim
    about stability, and it keeps one owner for the loss.
  * This is ordinary somatic and oocyte cell-cycle physiology; no variant,
    inhibitor or intervention is represented.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pkmyt1 import enzyme, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FeedbackInhibition(Component):
    """Active cyclin B-CDK1 marks Myt1 and is retained as the catalyst.

    The mark moves one Myt1 out of the active pool, which is how this cell
    records a loss of Myt1 activity. Removal returns it with one free
    phosphate, so the state is reversible and the protein is conserved.
    """
    source = __doc__
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    inhibit = cycle(rate=marking * kinase * active * atp,
                    per_cycle=[move(1, active, inhibited), move(1, atp, adp)],
                    publish_extent=True)
    restore = cycle(rate=removal * inhibited,
                    per_cycle=[move(1, inhibited, active), form(1, pi)], publish_extent=True)


inhibited = cell.stock(cytosol, "phospho_inhibited_pkmyt1", U)
parts: tuple[Component, ...] = (
    FeedbackInhibition(kinase=mobile, active=enzyme, inhibited=inhibited, atp=atp_c,
                       adp=adp_c, pi=phosphate_c).named("l11_pkmyt1_cdk1_feedback"),
)
# The phospho pool starts empty: it fills only from the active Myt1 pool,
# and only while an uninhibited cyclin B-CDK1 cohort exists to mark it.
start: dict[Stock, Quantity] = {inhibited: 0 * U}
