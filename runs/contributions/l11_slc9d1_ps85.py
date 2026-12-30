"""IGF1 marks Golgi SLC9D1 at Ser-85, which hands AKT1 to the membrane.

Which binding surface gains this form: the Golgi membrane pool of SLC9D1
gains a phospho-Ser-85 form, and that form alone presents an AKT1-binding
surface. UniProtKB Q6UWJ1 (2026_04) PTM and SUBUNIT: phosphorylation at
Ser-85 is induced by IGF1, and SLC9D1 interacts with AKT1 when
phosphorylated at Ser-85, the interaction facilitating membrane
translocation and activation of AKT1 (MEASURED, PMID 40285646). The
phospho-site, the strict dependence of the interaction on it, and the
direction of the effect are taken from that annotation.

How the change affects a reaction: AKT1 taken from the dephosphorylated
cytosolic pool of l04_clk2 is delivered into the PIP3-associated membrane
AKT1 pool that l10_sin1 reads as its client, so the mTORC2/SIN1
phosphorylation of AKT1 gains substrate exactly when IGF1 receptor activity
is present. At the origin, the same step depletes the resting cytosolic
AKT1 that the PP2A-B56B route of l04_clk2 refills, so the two routes now
share one AKT1 pool and respond to each other.

Conservation across states: SLC9D1 is never consumed. It cycles between the
bare Golgi form, the phospho form, and the phospho form occupied by AKT1,
and the handoff returns it to the phospho form, so it behaves as a
translocation factor rather than as cargo. AKT1 is likewise conserved: one
molecule leaves the cytosolic pool and one arrives in the membrane pool.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * Responsible kinase: the entry says the mark is IGF1-induced but does
    not name the kinase, and this module does not invent one. The active
    IGF1-IGF1R complex of l06_igf1r, which already has its own access
    policy, is read as the IGF1-dependent input and retained as a catalyst.
    That term ABSORBS whatever intermediate kinase carries the mark, so the
    rate is an effective one per unit active receptor; naming the kinase
    later replaces the term without changing the states. ASSUMED magnitude,
    BORROWED 1/(U^2 T) kinase scale from the LKB1 priming step of
    l05_gamma1 at unit ATP, with one ATP spent per mark and released as ADP
    into the shared l10_exchange pools.
  * Destination membrane: the entry says "membrane translocation" without
    naming the membrane, while SLC9D1 itself is annotated to the Golgi
    apparatus membrane. This module reads the destination as the
    PIP3-associated membrane AKT1 pool of l10_sin1, which is the only
    membrane AKT1 pool this cell declares and the one whose activation
    reaction exists. If the cited work places the acceptor pool at the
    Golgi instead, only the target stock changes, not the mechanism.
  * ASSUMED, replaceable: 1/(U T) association and 0.5/T release for the
    AKT1 contact and 1/T handoff, borrowed from the l11_relch tether and
    carrier scales; no affinity or residence time is reported for this
    interaction. The effective 0.2/T loss of the Ser-85 mark absorbs
    unassigned phosphatase activity on this site, which has no owner in
    this cell, and releases the phosphate into the shared pool of l10_nak
    so the mark is followed in both directions. Only the unoccupied
    phospho form is dephosphorylated, which keeps a handoff in progress
    from being interrupted; whether AKT1 binding actually protects the site
    is unknown, not zero, and is flagged here rather than assumed silently.
  * Abundance: no copy number for SLC9D1 is supplied with this annotation,
    and the entry carries a Precursor flag, so the mature Golgi fraction is
    unknown, not zero. The free pool is held at an ASSUMED 1 U steady state
    by effective supply and first-order loss standing in for transcription,
    translation, maturation and turnover, which no Translation in this cell
    provides for this gene. IGF1 P05019, named beside this annotation, acts
    only through the receptor handle above; no ligand pool is declared here.
  * This is an ordinary growth-factor signalling step in a somatic cell.
    The entry's disease note is not modeled and no variant is represented.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l04_clk2 import inactive as cytosolic_akt1
from runs.contributions.l06_igf1r import active as receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_sin1 import client as membrane_akt1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ser85Mark(Component):
    """The active IGF1 receptor marks Golgi SLC9D1 at Ser-85 and is retained.

    One ATP is spent per mark and leaves as ADP, and the effective
    phosphatase returns the carrier to its bare form with one free
    phosphate, so the site is not a one-way sink.
    """
    source = __doc__
    kinase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    loss = parameter(0.2 / T, nonnegative=True)
    mark = cycle(rate=rate * kinase * bare * atp,
                 per_cycle=[move(1, bare, marked), move(1, atp, adp)], publish_extent=True)
    strip = cycle(rate=loss * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)


class AktHandoff(Component):
    """Only the phospho-Ser-85 carrier binds AKT1, then releases it at the membrane.

    Binding takes one cytosolic AKT1 and occupies one marked carrier;
    release returns both unchanged; the handoff returns the carrier and puts
    the AKT1 into the membrane pool. AKT1 is conserved in every path, and
    the carrier is never consumed.
    """
    source = __doc__
    marked: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=association * marked * soluble,
                   per_cycle=[move(1, marked, occupied), spend(1, soluble)], publish_extent=True)
    disengage = cycle(rate=release * occupied,
                      per_cycle=[move(1, occupied, marked), form(1, soluble)], publish_extent=True)
    hand_off = cycle(rate=transfer * occupied,
                     per_cycle=[move(1, occupied, marked), form(1, delivered)], publish_extent=True)


bare = cell.stock(cytosol, "golgi_slc9d1", U)
marked = cell.stock(cytosol, "golgi_slc9d1_ps85", U)
occupied = cell.stock(cytosol, "golgi_slc9d1_ps85_akt1", U)
parts: tuple[Component, ...] = (
    Ser85Mark(kinase=receptor, bare=bare, marked=marked, atp=atp_c, adp=adp_c,
              pi=phosphate_c).named("l11_slc9d1_ser85_mark"),
    AktHandoff(marked=marked, occupied=occupied, soluble=cytosolic_akt1,
               delivered=membrane_akt1).named("l11_slc9d1_akt1_handoff"),
    # Marking and loss both draw on the bare carrier.
    Access(pool=bare).named("l11_slc9d1_access"),
    synthesis(bare, 0.1 * U / T,
              source="Assumed effective SLC9D1 supply balancing 0.1/T loss at a 1 U Golgi pool."),
    degradation(bare, 0.1 / T,
                source="Assumed 10 T carrier lifetime. Marked and AKT1-occupied carrier is "
                       "protected here, so the handoff cohort is not lost mid-transfer."),
)
# The carrier starts bare at its assumed steady state, so the marked form
# and every AKT1 delivery depend on active IGF1 receptor being supplied.
start: dict[Stock, Quantity] = {bare: 1 * U, marked: 0 * U, occupied: 0 * U}

parts = (*parts, *shared_draws(marked))
