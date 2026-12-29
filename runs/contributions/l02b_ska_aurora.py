"""Aurora marks the assembled Ska hexamer and takes it out of the
dockable pool, so chain supply only limits attachment in the states
where the mark is being removed.

The assignment asks whether SKA3 or SKA1 supply can limit a functional
complex, and asks to separate shared membership from direct binding.
The cell already builds the complex: l01_ska2 pairs SKA1 with SKA2,
l01_ska3 primes SKA3 with CDK1, forms the trimer and the hexamer and
docks it on engaged KMN, l01_ska1_pp1 hangs PPP1CA off the docked
hexamer and l12_ska_lattice adds the load-bearing lattice contact.
Record PMIDs 19289083 (Gaitanos 2009 EMBO J 28:1442) and 19360002
(Theis 2009 EMBO J 28:1453) established SKA3/C13orf3 membership in
that complex, which is what those modules encode, so repeating the
assembly would duplicate them.

The missing, supported step is the one that separates the two things
the assignment asks to distinguish. Measured, Chan 2012 J Cell Biol
196:563, PMID 22371557, human mitotic cells: Aurora B directly
phosphorylates SKA1 and SKA3 in vitro, phosphomimetic SKA1 and SKA3
impair Ska recruitment to kinetochores, Ska recruitment depends on the
KMN network, and the phosphorylation weakens the Ska-KMN interaction
rather than the complex itself. So the mark removes a direct binding
surface while shared membership is untouched: a marked hexamer still
holds two copies each of SKA1, SKA2 and primed SKA3, and this module
keeps them together in one stock rather than taking the complex apart.

What changes over time: assembled hexamers move between a dockable and
an Aurora-marked state. Marking spends one ATP and returns ADP;
removal releases one phosphate.

What another component sees, by stock:

* runs.contributions.l01_ska3 owns primed_ska_hexamer and spends it to
  dock on engaged KMN. Every marked hexamer is one that cannot dock,
  so kmn_ska falls, and with it the PPP1CA docking in
  runs.contributions.l01_ska1_pp1 and the lattice contact in
  runs.contributions.l12_ska_lattice. That file now carries the finite
  share policy its hexamer pool needs, since marking is its second
  consumer.
* runs.contributions.l07_shoc2 owns the PPP1CA pool. It is read here,
  never spent, and sets how fast the mark comes off. Because
  l01_ska1_pp1 and l12_ska_lattice spend PPP1CA onto docked hexamers,
  drawing that pool down slows mark removal, which is the documented
  direction: Ska itself brings PP1 to the kinetochore and PP1 opposes
  Aurora substrates there (PMID 26981768, already cited in
  l01_ska1_pp1). Reading rather than spending keeps this bounded, and
  the saturating term means removal can never exceed its first-order
  ceiling however much PPP1CA is present.
* ATP, ADP (runs.contributions.l10_exchange) and phosphate
  (runs.contributions.l10_nak) are debited and credited as usual, so
  the mark is not free.

Conditional on the relevant cell state: the rate scales with the
assembled chromosomal passenger complex from
runs.contributions.l01_aurkc_borealin, so with no CPC there is no mark
and chain supply alone sets docking. l01_knl places the mitotic
kinetochore cohort in the cytosol subject after nuclear envelope
breakdown while l01_aurkc_borealin places the CPC in the nucleus
subject; reading the CPC amount across the two is a stated
approximation of the one mitotic space they share after breakdown, not
a transport step.

Suggested comparison, once runs are enabled again: at matched SKA3 and
SKA1 pulses vary the CPC and read docked kmn_ska, then repeat with
PPP1CA varied. Supply should limit docking only while the mark is
being removed. Nothing here predicts a chromosome segregation outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_aurkc_borealin import complex_c
from runs.contributions.l01_ska3 import hexamer
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AuroraSkaExclusion(Component):
    """One effective Aurora mark per hexamer switches KMN docking off."""

    source = (
        "Measured, Chan 2012 J Cell Biol 196:563 (PMID 22371557), "
        "human mitotic cells: Aurora B phosphorylates SKA1 and SKA3 "
        "directly in vitro, phosphomimetic SKA1 and SKA3 impair Ska "
        "kinetochore recruitment, and the Ska-KMN interaction is "
        "weakened. Direction only; the paper gives no rate, no site "
        "occupancy and no affinity, so none is taken. Assumed: one "
        "effective mark per hexamer acting as an all-or-none docking "
        "switch. What that lumping absorbs is the real count, at least "
        "two SKA1 and two SKA3 copies per hexamer with several Aurora "
        "sites each, and any graded weakening between them; the "
        "phosphomimetic result supports the direction, not a count. "
        "Assumed: marking acts on the assembled hexamer only. Marking "
        "of free chains or of the trimer is not resolved, which this "
        "state absorbs, and the hexamer is held together throughout, "
        "matching the report that the KMN contact and not complex "
        "membership is what the mark disrupts. Borrowed: the 1/(U U T) "
        "kinase transfer scale of l01_ska3's CDK1 priming step and its "
        "0.5/T reverse scale, so an unopposed mark and the existing "
        "2 T hexamer dwell are on the same footing. Assumed: a 1 U "
        "half-saturating PPP1CA term for removal, the house half-scale "
        "and the standard choice where a phosphatase is read as access "
        "rather than held; PP1 is the family representative here as in "
        "l01_ska1_pp1, with PP2A-B56 at kinetochores not resolved and "
        "absorbed into the same term. Aurora C with INCENP, CDCA8 and "
        "BIRC5 stands for the Aurora B passenger complex, the same "
        "family substitution l01_ska1_pp1 made for PPP1CA; the kinase "
        "is retained through every mark. One ATP per mark with ADP "
        "returned and one phosphate released on removal, water and "
        "protons buffered."
    )
    kinase: Stock = reads_amount(U)
    dockable: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    phosphatase_half = parameter(1 * U, within=(0.001, 1000))
    mark = cycle(
        rate=transfer * kinase * dockable * atp,
        per_cycle=[move(1, dockable, marked), move(1, atp, adp)],
        publish_extent=True,
    )
    erase = cycle(
        rate=removal * marked * phosphatase / (phosphatase_half + phosphatase),
        per_cycle=[move(1, marked, dockable), form(1, pi)],
        publish_extent=True,
    )


# Owned here: the marked hexamer only. The hexamer pool and its share
# policy stay with l01_ska3, PPP1CA with l07_shoc2, the CPC with
# l01_aurkc_borealin, ATP and phosphate with l10_exchange and l10_nak.
# No synthesis or degradation is declared for this state: it is a
# phosphorylation state of a complex whose chains have no Translation
# in this cell, and l01_ska2 still owns the deliberate omission of free
# chain turnover. Zero is a stated starting condition, not an unknown;
# the state fills only when l01_ska3 supplies hexamers and the CPC is
# present, which is the conditional part of this mechanism.
marked = cell.stock(cytosol, "aurora_marked_ska_hexamer", U)
parts: tuple[Component, ...] = (
    AuroraSkaExclusion(kinase=complex_c, dockable=hexamer, marked=marked,
                       phosphatase=ppp1ca, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l02b_ska_aurora_exclusion"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
