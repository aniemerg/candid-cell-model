"""CRL5-ASB7 shortens the life of spindle PSRC1, unless microtubules
shield it, so how much PSRC1 is left for KIF2A depends on the polymer
it is helping to destroy.

The client whose lifetime changes. Measured, Uematsu 2016 J Cell Biol
215:95 (PMID 27697924): ASB7, a cullin-5-interacting SOCS-box protein,
ubiquitinates DDA3 and marks it for proteasomal degradation;
microtubules block the ASB7-DDA3 interaction and so stabilize DDA3;
ASB7 knockdown lowered microtubule polymerization and raised the
fraction of cells with unaligned chromosomes, and deleting DDA3
reversed that. Measured, Zhou 2024 Nat Commun 15:6177 (PMID 39039081):
the CRL5(ASB7) receptor module is ASB7 with Elongin B and Elongin C,
and ASB7 repeats ANK3-6 form one groove that takes a single conserved
internal helical degron. DDA3 is the former name of PSRC1, the gene
this cell already carries as spindle PSRC1.

What is new. runs.contributions.l09_asb7 builds the free CRL5-ASB7
ligase and spends it on chromatin-tethered SUV39H1 turnover.
runs.contributions.l12b_kif2a_psrc1 supplies spindle PSRC1 as a closed
pulse that nothing removes, which is exactly the gap here: PSRC1 had no
lifetime at all. This module gives it one, through the ligase that
already exists, and makes the loss conditional on the polymer that the
same PSRC1 is shortening.

What changes over time: free CRL5-ASB7 and a charged ubiquitin package
convert spindle PSRC1 into a tagged form, the proteasome takes it up and
returns peptide equivalents. The tagging rate falls as microtubule
polymer rises.

What another component sees, by stock:

* runs.contributions.l12b_kif2a_psrc1 owns spindle_psrc1 and spends it
  to recruit KIF2A. PSRC1 degraded here is PSRC1 that never recruits a
  motor, so less polymer is shortened and fewer dimers return to the
  soluble pool. That file now carries the finite share policy its PSRC1
  pool needs, since tagging is its second consumer. PSRC1 already in a
  pair is not touched: only the free recruiter is tagged, which matches
  the report that the interaction is with free DDA3 and is itself
  blocked once microtubules are involved.
* runs.contributions.l09_asb7 owns active_crl5_asb7 and its allocation
  policy. Every ligase molecule working on PSRC1 is one not docking on
  K9me3-HP1alpha to retire SUV39H1, so this module answers the
  availability half of the question directly: raising spindle PSRC1
  lowers SUV39H1 turnover at matched ligase, and the two clients share
  through the one policy that file declares.
* runs.contributions.l09_fem1a owns the charged ubiquitin packages and
  runs.contributions.l09_turnover owns the cytosolic proteasome
  capacity and its policy, so this client queues behind every other
  cytosolic client rather than getting its own service.
* runs.contributions.l06_ift74 owns the microtubule polymer. It is read
  here, never spent, and sets the shield. That closes a loop: polymer
  protects PSRC1, PSRC1 recruits KIF2A, and the pair shortens polymer.
  The loop is negative, so it damps rather than runs away, and the
  shield factor is bounded between zero and one whatever the polymer.

Reconciling the two reported locations. The record gives ASB7 as
chromosomal and PSRC1 as cytoplasmic. The ligase pool drawn on here is
the free one, not the K9me3-HP1alpha-tethered state, and PSRC1 is only
present in mitosis, when the envelope is open. As in l01_knl, which
puts the mitotic kinetochore cohort in the cytosol subject while
l09_asb7 keeps its nuclear ligase in the nucleus subject, reading the
free ligase across the two subjects is a stated approximation of the
one space they share after breakdown, not a transport step. The
mitotic condition is carried by spindle PSRC1 itself, which
l12b_kif2a_psrc1 supplies only for a mitotic run and leaves at zero by
default; l09_asb7's own cohort is described as interphase, so a run
that exercises both arms at once is mixing two phases of the cycle,
which this cell has no gate to separate.

Known gap, not fixed here. The charged ubiquitin package pool of
l09_fem1a has many spenders across the cell and no allocation policy of
its own. This module adds one more draw on it. Giving that pool a
policy belongs to its owner and would change every client at once, so
it is named rather than done.

Suggested comparison, once runs are enabled again: at fixed ligase and
donor, vary spindle PSRC1 and read tagged PSRC1, the PSRC1-KIF2A pair,
polymer, soluble dimers and SUV39H1 turnover; then repeat with polymer
pre-supplied to see the shield hold PSRC1 up. Nothing here predicts a
chromosome alignment outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_asb7 import active as ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Process, free as proteasome
from runs.contributions.l12b_kif2a_psrc1 import recruiter
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShieldedDegronTagging(Component):
    """One helical degron per PSRC1, hidden while microtubules are up."""

    source = (
        "This is the l09_spop.Tagging law with one factor added, not a "
        "new scheme: same 1/(U U T) coefficient, same one precharged "
        "donor package per client, same pooling of chain length and "
        "multivalency into that coefficient. It is written out rather "
        "than subclassed because the shield needs a second read. "
        "Measured, PMID 39039081: ASB7 ANK3-6 forms a single groove "
        "for one conserved internal helical degron, which is what "
        "justifies one client per ligase encounter here rather than an "
        "assumed stoichiometry. Measured, PMID 27697924: microtubules "
        "block the ASB7-DDA3 interaction and stabilize DDA3, and ASB7 "
        "loss lowers microtubule polymerization. Direction only: no "
        "affinity, rate or half-shielding polymer level is reported, "
        "so the 1 U half-shield is assumed, the house half-scale, and "
        "is the first number here to replace. The shield is written as "
        "a factor that is one at zero polymer and one half at 1 U, the "
        "form l12b_rsph3_iqub uses for its calcium condition and "
        "l01_iqcb1 before it, so it never divides by a pool that can "
        "be empty and never reverses sign. What the factor absorbs: "
        "whether the block is steric occlusion of the degron on a "
        "lattice-bound PSRC1 or sequestration of PSRC1 away from the "
        "ligase. The record distinguishes neither, and neither does "
        "this. Assumed: only the free recruiter is a client; PSRC1 "
        "already paired with KIF2A is left alone, which is the "
        "simplest reading of a microtubule-blocked interaction."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    shield_half = parameter(1 * U, within=(0.001, 1000))
    tag = cycle(
        rate=transfer * ligase * donor * client * shield_half / (shield_half + lattice),
        per_cycle=[spend(1, donor), spend(1, client), form(1, tagged)],
        publish_extent=True,
    )


# Owned here: the tagged client and its two service states. The ligase
# stays with l09_asb7, the donor with l09_fem1a, the proteasome and its
# policy with l09_turnover, PSRC1 with l12b_kif2a_psrc1 and the polymer
# with l06_ift74. No synthesis is declared for PSRC1: l12b_kif2a_psrc1
# owns its supply and deliberately supplies it as a mitotic pulse, and a
# producer here would give it two owners. No first-order degradation
# either: this module is the resolved loss route, so adding an
# unexplained one beside it would double-count. Each state is spent by
# exactly one component, so none needs a policy of its own. All three
# start at zero as a stated condition, not as an unknown.
tagged = cell.stock(cytosol, "tagged_spindle_psrc1", U)
busy = cell.stock(cytosol, "proteasome_psrc1", U)
retired = cell.stock(cytosol, "psrc1_peptide_units", U)
parts: tuple[Component, ...] = (
    ShieldedDegronTagging(ligase=ligase, donor=donor, client=recruiter, tagged=tagged,
                          lattice=polymer).named("l02b_asb7_tag_psrc1"),
    Delivery(extracted=tagged, available=proteasome, occupied=busy).named("l02b_deliver_psrc1"),
    Process(bound=busy, free=proteasome, products=retired).named("l02b_process_psrc1"),
)
# One PSRC1 is counted across the spindle pool, the KIF2A pair, the
# tagged form and the occupied proteasome slot until it leaves as
# peptide equivalents.
start: dict[Stock, Quantity] = {tagged: 0 * U, busy: 0 * U, retired: 0 * U}
