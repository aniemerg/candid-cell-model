"""PKC-marked LRRK1 is the form that phosphorylates RAB7A at Ser-72.

Which step uses the active form: only the PKC-phosphorylated LRRK1 marks
RAB7A. Bare LRRK1 sits in the cytosol and does nothing, so the whole route
is conditional on active PKC being present.

What changes for the substrate: RAB7A-GTP moved into the Ser-72 state leaves
the plain GTP pool of l08_mcc that the endosome maturation route and the
cargo handoff of l11_rab5c_egf read, so those steps lose substrate exactly
while the modified pool grows. The Rab and its bound nucleotide are
conserved: the mark is added on top of the GTP form and the effective
phosphatase returns it, so no Rab is created, destroyed or reset to GDP
here, and the GTP-hydrolysis arm stays with its own owner.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * UniProtKB Q38SD2 (2026_04) PTM: protein kinase C isozymes PRKCA, PRKCB,
    PRKCG, PRKCE, PRKCZ and PRKCT phosphorylate LRRK1 at Thr-1061, Ser-1064,
    Ser-1074 and Thr-1075, and phosphorylation at Ser-1064, Ser-1074 and
    Thr-1075 activates the kinase activity of LRRK1 to phosphorylate RAB7A
    (MEASURED, PMID 36040231). Direction, the activating subset of sites and
    the substrate come from that annotation. The site on RAB7A is Ser-72,
    the reported LRRK1 site; the state is named for it.
  * The three activating marks are lumped into one effective mark. That
    ABSORBS site order and any partial activity between the first and last
    mark, and leaves out Thr-1061, which the same annotation does not place
    in the activating set. The entry also reports that autophosphorylation
    is inhibited in the dimeric state (PMID 22952686, PMID 37857821); no
    dimer state is declared here, so the bare pool stands for whatever
    monomer-dimer mixture exists, which is unknown, not zero.
  * Kinase pool: the annotation is explicitly broad across PKC isozymes, so
    a generic active PKC pool is the right granularity. This cell declares
    one cytosolic active PKC pool, in l09_klhl3, whose label carries its
    original distal-nephron context; it is read here as the generic active
    PKC and retained as a catalyst. An isozyme-specific cytosolic pool, when
    one is declared, replaces the term without changing the states.
  * No LRRK1 pool existed. This module declares it, its effective supply and
    its loss, and owns all three: an ASSUMED 1 U steady state from 0.1 U/T
    supply against 0.1/T loss, standing in for transcription, translation
    and turnover, which no Translation here provides for this gene. No copy
    number is supplied with this annotation, so the amount is unknown, not
    zero. The active form carries no separate loss, so marked LRRK1 is
    protected until the mark is removed, which keeps one owner for the loss.
  * Rates: ASSUMED 1/(U^2 T) effective marking at unit kinase, substrate and
    ATP for both phosphorylation steps, BORROWED from the LKB1 priming scale
    of l05_gamma1, with one ATP spent and released as ADP into the shared
    l10_exchange pools each time. ASSUMED effective 0.2/T removal of either
    mark, a 5 T dwell, absorbing unassigned phosphatase activity on LRRK1
    and on RAB7A Ser-72, neither of which has an owner in this cell; the
    freed phosphate goes to the shared pool of l10_nak, so the marks are
    followed in both directions.
  * The RAB7A-GTP pool of l08_mcc now has a second draw and carries no
    `share` policy; that policy belongs to its owner, not to this module,
    which declares no policy for a stock it does not own.
  * What the Ser-72 form does to effectors is deliberately not modeled. The
    literature direction is enhanced RILP engagement and perinuclear
    lysosome positioning, and RILP has no stock in this cell; asserting an
    effector consequence without that partner would be a disconnected
    claim, so this module stops at substrate availability. The entry's
    skeletal disease note is not modeled and no variant is represented.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_mcc import gtp as rab7_gtp
from runs.contributions.l09_klhl3 import pkc
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KinaseMark(Component):
    """One effective mark switches a kinase pool between bare and active.

    Used twice here, for PKC acting on LRRK1 and for active LRRK1 acting on
    RAB7A-GTP. The marking enzyme is retained, one ATP is spent per mark and
    the effective phosphatase returns the substrate with one free phosphate,
    so every state is reversible and the marked protein is conserved.
    """
    source = __doc__
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    mark = cycle(rate=rate * enzyme * bare * atp,
                 per_cycle=[move(1, bare, marked), move(1, atp, adp)], publish_extent=True)
    reverse = cycle(rate=removal * marked,
                    per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)


bare = cell.stock(cytosol, "cytosolic_lrrk1", U)
active = cell.stock(cytosol, "phospho_active_lrrk1", U)
marked = cell.stock(cytosol, "rab7a_gtp_ps72", U)
parts: tuple[Component, ...] = (
    KinaseMark(enzyme=pkc, bare=bare, marked=active, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l11_lrrk1_pkc_activation"),
    KinaseMark(enzyme=active, bare=rab7_gtp, marked=marked, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l11_lrrk1_rab7a_ser72"),
    # Marking and loss both draw on the bare LRRK1 pool.
    Access(pool=bare).named("l11_lrrk1_access"),
    synthesis(bare, 0.1 * U / T,
              source="Assumed effective LRRK1 supply balancing 0.1/T loss at a 1 U cytosolic pool."),
    degradation(bare, 0.1 / T,
                source="Assumed 10 T lifetime for unmarked LRRK1. The active form is protected "
                       "while marked, so one owner keeps the loss."),
)
# LRRK1 starts bare at its assumed steady state and no RAB7A is marked, so
# both the PKC dependence and the substrate effect are visible from zero.
start: dict[Stock, Quantity] = {bare: 1 * U, active: 0 * U, marked: 0 * U}
