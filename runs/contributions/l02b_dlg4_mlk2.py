"""PSD-95's SH3 domain holds MLK2 at the GluK2 receptor, and that is
where active MLK2 comes from, so the MKK and JNK arm finally has a
source.

The step behind the signed edge, and its real direction. The edge
establishes nothing, so the one cited record was read. Measured,
Savinainen 2001 J Biol Chem 276:11382 (PMID 11152698, HN33 neuronal
cells and rat brain preparations): MLK2 and MLK3 associate with PSD-95
through PSD-95's SH3 domain; GluR6 expression activates JNKs and causes
neuronal apoptosis; deleting GluR6's PSD-95-binding site lowers both
JNK activation and toxicity; a PSD-95 construct with a deficient SH3
domain inhibits GluR6-induced JNK activation; and dominant-negative
MLK2, MLK3, MKK4 or MKK7 each lower it. The authors' chain is GluR6 to
PSD-95 to MLK2 or MLK3 to MKK4 or MKK7 to JNK.

So the dependence in the record runs from PSD-95 to MLK2, the opposite
of the edge's direction. What the edge can honestly be read as is the
association itself: the MLK2:PSD-95 complex is the competent form, and
that is what this module builds. Nothing here claims MLK2 raises PSD-95.

What is new. runs.contributions.l06_mlk2 owns active MLK2 and spends it
on MKK4 and MKK7, but that pool had no producer at all, only an
optional pulse set to zero, so the whole MLK2 arm of the JNK cascade ran
on a supplied cohort rather than on anything in the cell. This module
gives it one, conditional on PSD-95 and on surface GluK2, which is
exactly the dependence the record measures. runs.contributions.l03_grik2
already carries GluK2 homomers to the surface and gates them on
glutamate, and runs.contributions.l12_mlk3 and l11_lzk carry the MKK7
and MKK4 pools beyond.

What changes over time: resting MLK2 and free PSD-95 pair reversibly on
the SH3 site, at a rate that rises with surface GluK2; the anchored
kinase then autoactivates, spending ATP, releasing the PSD-95 and
entering the active pool l06_mlk2 draws on.

What another component sees, by stock:

* runs.contributions.l06_mlk2 owns active MLK2 with its own loss. It
  now has a source, so MKK4 and MKK7 activation there, and the primed
  and fully active JNK that module compares, respond to PSD-95 and to
  GluK2 rather than to a hand-set kinase pulse. That is the downstream
  partner change the assignment asks for, reached through the chain the
  record gives.
* runs.contributions.l12_scribble owns the PSD-95 pool. Every PSD-95
  holding a kinase is one unavailable to the LLGL2 complex there and to
  the many receptor and adaptor contacts that draw on the same pool,
  among them l01_grin2a_dlg4, l08_dlg4, l01_nlgn1_dlg4, l02_nlgn3_dlg4,
  l06_lrrtm2_dlg4, l01_syngap1_dlg4, l01_cript_dlg4, l12_salm_dlg4 and
  l12b_mpp2_dlg4. The PSD-95 is returned on release and on activation,
  so the scaffold is recycled and not consumed.
* runs.contributions.l03_grik2 owns the surface GluK2 states. They are
  read, never spent: the PDZ contact that the record shows is required
  is represented as receptor abundance setting the anchoring rate, not
  as a stoichiometric contact, because this module does not resolve
  which receptor the anchored kinase sits on.
* runs.contributions.l10_exchange owns ATP and ADP and the policy on
  ATP, so autoactivation queues behind every other ATP consumer.

What the receptor term absorbs. The record shows that removing GluR6's
PSD-95-binding site lowers JNK activation, which is a requirement for
the PDZ contact, and it shows the SH3 domain carries the kinase. Those
are two contacts on one PSD-95, and this module resolves only the
second, letting the first enter as a saturating abundance term. What
that lumps is the receptor:PSD-95 contact itself, its stoichiometry,
and which gating state of GluK2 carries it; the sum of the three
surface states is read, because a PDZ contact to the receptor tail has
no reported gating dependence even though the record's title speaks of
receptor activation. Resolving it would mean adding the GluK2:PSD-95
PDZ contact as its own complex, which is the next step here.

Known gap, not fixed here. The PSD-95 pool has many consumers across
the cell and no allocation policy of its own. This module adds one
more. Giving it a policy belongs to its owner, l12_scribble, and would
change every PSD-95 contact at once, so it is named.

MLK3 is left alone. The record pairs MLK2 and MLK3 throughout, and
l12_mlk3 carries MLK3 in this cell, but that module uses it as the
MKK7 pool's owner rather than as a scaffolded kinase, so adding a
second anchoring route there would change its role rather than add to
it. Only the MAP3K10 arm the assignment names is built.

Conditional on the relevant state: nothing runs without resting MLK2,
free PSD-95 and surface GluK2, and GluK2 itself needs the optional ER
subunit pulse of l03_grik2. All are zero by default. Neuronal context
in the record, HN33 cells and rat brain; nothing here is conditional on
a neuronal marker, which is a limitation, and no apoptotic or
excitotoxic outcome is inferred from the JNK readout.

Suggested comparison, once runs are enabled again: supply resting MLK2
and PSD-95, then vary surface GluK2 and read the anchored kinase,
active MLK2, activated MKK4 and MKK7 and JNK, against a run with PSD-95
withheld. Nothing here predicts seizure susceptibility or neuronal
death.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_grik2 import closed, inactive, opened
from runs.contributions.l06_mlk2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sh3Anchoring(Component):
    """One resting MLK2 per PSD-95 SH3 site, scaled by surface GluK2."""

    source = (
        "Measured, PMID 11152698: MLK2 associates with PSD-95 through "
        "PSD-95's SH3 domain, and both that domain and GluR6's "
        "PSD-95-binding site are needed for GluR6-induced JNK "
        "activation. Direction and requirement only, from association "
        "and dominant-negative experiments, so no affinity, "
        "stoichiometry or rate is taken. Assumed: one kinase per SH3 "
        "site. Borrowed: 1/(U T) association and 0.5/T release, the "
        "house contact scale, so this contact bids for PSD-95 on the "
        "same assumed terms as the receptor and adaptor contacts "
        "already drawing on that pool. Assumed: a 1 U half-saturating "
        "surface GluK2 term, the house half-scale, read and not "
        "consumed; it is one at saturation and zero without receptor, "
        "so no anchoring happens without GluK2, and it never divides "
        "by a pool that can be empty. PSD-95 is returned whole on "
        "release."
    )
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    shut: Stock = reads_amount(U)
    open_state: Stock = reads_amount(U)
    desensitized: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    receptor_half = parameter(1 * U, within=(0.001, 1000))
    _receptor = shut + open_state + desensitized
    bind = cycle(
        rate=association * scaffold * kinase * _receptor / (receptor_half + _receptor),
        per_cycle=[move(1, kinase, anchored), spend(1, scaffold)],
        publish_extent=True,
    )
    leave = cycle(rate=off * anchored, per_cycle=[move(1, anchored, kinase), form(1, scaffold)])


class AnchoredAutoactivation(Component):
    """The anchored kinase activates itself and lets the scaffold go."""

    source = (
        "Assumed, as the step the record's chain implies between "
        "anchoring and MKK activation: clustering on the scaffold lets "
        "the kinase activate, and the scaffold is released rather than "
        "carried into the active pool, so PSD-95 acts catalytically. "
        "PMID 11152698 shows the requirement, not this reaction, so "
        "this is the replaceable part. Borrowed: one lumped effective "
        "transfer at 1/(U T) per unit ATP, the same lumping "
        "l01_stk36_activation uses for the two activation-loop "
        "phosphates of another MAP kinase kinase kinase, with its "
        "stated reason; what that absorbs is the real number of "
        "activation-loop sites on MLK2 and whether they are written in "
        "trans between two anchored kinases. One ATP per event with "
        "ADP returned and the phosphate retained on the active kinase, "
        "so no free phosphate is released here. The active form enters "
        "the pool l06_mlk2 owns, which also owns its loss; no "
        "synthesis is declared for that pool from here."
    )
    anchored: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    fire = cycle(
        rate=transfer * anchored * atp,
        per_cycle=[move(1, anchored, activated), form(1, scaffold), move(1, atp, adp)],
        publish_extent=True,
    )


# Owned here: the resting kinase and the anchored complex, following
# l01_stk36_activation, which declares an unmarked kinase pool beside
# the active pool l12_stk36 owns. PSD-95 stays with l12_scribble, the
# GluK2 states with l03_grik2, ATP with l10_exchange, and active MLK2
# with l06_mlk2, which keeps its own loss. Zero starting amounts are
# stated conditions, not unknowns.
resting = cell.stock(cytosol, "resting_map3k10", U)
anchored = cell.stock(cytosol, "dlg4_sh3_map3k10", U)
parts: tuple[Component, ...] = (
    # Three claims fall on the resting kinase, anchoring, its own loss
    # and nothing else, and two on the anchored complex, release and
    # autoactivation, so both get the one ceiling of their owner.
    Access(pool=resting).named("l02b_resting_map3k10_access"),
    Access(pool=anchored).named("l02b_dlg4_sh3_map3k10_access"),
    Sh3Anchoring(scaffold=dlg4, kinase=resting, anchored=anchored, shut=closed,
                 open_state=opened, desensitized=inactive).named("l02b_dlg4_mlk2_anchoring"),
    AnchoredAutoactivation(anchored=anchored, activated=active, scaffold=dlg4, atp=atp_c,
                           adp=adp_c).named("l02b_dlg4_mlk2_autoactivation"),
    synthesis(resting, 0 * U / T,
              source="No MAP3K10 translation in the cell yet. Optional resting cohort; this is "
                     "the ceiling on the whole route, so a run that wants it sets it."),
    degradation(resting, 0.1 / T,
                source="No measured MAP3K10 half-life. Match the free MLK3 and active MLK2 "
                       "lifetime of 10 T that l06_mlk2 and l12_mlk3 use. Anchored kinase is not "
                       "retired here, following how those files protect engaged states."),
)
# One MLK2 is counted across the resting pool, the anchored complex and
# the active pool of l06_mlk2; one PSD-95 in the anchored complex on top
# of whatever its other contacts hold.
start: dict[Stock, Quantity] = {resting: 0 * U, anchored: 0 * U}
