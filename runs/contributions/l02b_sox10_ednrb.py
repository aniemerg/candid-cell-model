"""SOX10 sitting on the EDNRB enhancer is what puts the receptor on the
surface, so the endothelin arm stops running on a hand-set pulse.

The step behind the signed edge. The edge establishes nothing, so the
records were read. Measured, Zhu 2004 Nat Genet 36:732 (PMID 15170213,
mouse neural crest-derived enteric neuron precursors and reporter
analysis): SOX10 regulates endothelin receptor-B directly and
spatiotemporally through its own element, which is why loss of either
gene converges on the same enteric phenotype. PMID 16623715 is the
second record and adds no separate rate used here. So the physiological
step is transcriptional: SOX10 occupies the EDNRB element and that
occupancy is what supplies the receptor.

What is new, and what it replaces. runs.contributions.l05_ednrb owns
surface EDNRB and supplies it with an optional delivery term set to
zero, so the ET-1 occupancy, the CREB arm there and the EDN3 route in
runs.contributions.l01b_edn3_ednrb have all been running on a receptor
cohort put in by hand. runs.contributions.l05_sox10 owns the nuclear
SOX10 states and its MITF-PAX3 arm. Nothing connected the factor to
this target. This module is that connection.

The limited case, stated plainly. This cell can resolve a SOX10 target
gene properly: runs.contributions.l04b_gjb1_sox10 takes the GJB1
promoter through accessibility, the shared transcription and
translation machinery and SEC61 insertion. This module does not. It
lumps transcription, translation, membrane insertion and surface
delivery into one effective per-site production rate. What that absorbs
is the whole of it: RNA polymerase and ribosome competition, the
accessibility state of the locus, the transcript pool, SEC61 and the
secretory route for a seven-pass receptor, and any post-transcriptional
control. The reason is honesty about scope rather than preference: the
resolved route next door is the replacement, and this step should be
rewritten against it rather than extended. What the effective rate does
buy is that surface EDNRB now responds to SOX10 at all.

What another component sees, by stock:

* runs.contributions.l05_sox10 owns the available nuclear SOX10 pool and
  its allocation. SOX10 held on this element is SOX10 not pairing with
  PAX3 on the MITF locus there, so this module lowers the MITF
  transcript output that file compares, and it is also SOX10 not
  available to the ERK2 Thr240 and Thr244 marks, so the ERK arm sees
  less substrate. The factor is returned whole on release; only
  unphosphorylated SOX10 binds, which is that module's own limiting
  case for promoter occupancy and is reused rather than re-argued.
* runs.contributions.l05_ednrb owns the surface receptor. It gains a
  real source, so the ET-1-occupied receptor, the CREB arm there and
  the EDN3 occupancy in l01b_edn3_ednrb all become functions of SOX10
  rather than of a supplied cohort. Nothing is spent from that pool
  here and its own supply term is untouched, so it keeps one owner for
  supply and one allocation policy, both in its own file.

The downstream partner change the assignment asks for is on that side:
more enhancer occupancy means more surface EDNRB and so more
endothelin-occupied receptor for whatever reads it.

Conditional on the relevant state: nothing runs without nuclear SOX10
and a supplied element cohort, and the element is declared here at
zero, so the reference cell is unchanged. Neural crest and enteric
precursor context in the record; nothing here is conditional on a crest
marker, which is a limitation, and the melanocyte pulse l05_sox10
describes is a different context sharing the same factor pool.

Suggested comparison, once runs are enabled again: supply the element
cohort and nuclear SOX10, then read occupied elements, surface EDNRB,
ET-1-occupied receptor and the MITF transcript output together, so the
trade between the two SOX10 targets is visible. Nothing here predicts
enteric neuron development.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ednrb import receptor
from runs.contributions.l05_sox10 import free as sox10
from runs.nuclear_inventory import cell, nucleus


class EnhancerOccupancy(Component):
    """One SOX10 per EDNRB element, returned when it lets go."""

    source = (
        "Measured, PMID 15170213: SOX10 directly and spatiotemporally "
        "regulates endothelin receptor-B in neural crest-derived "
        "enteric neuron precursors. Direction only; no occupancy, "
        "affinity or residence time is reported, so none is taken. "
        "Assumed: one SOX10 per element, the one-factor-per-element "
        "geometry every SOX10 target in this cell uses. Borrowed: "
        "1/(U T) accessible capture and a 2 T residence, the same "
        "scales l04b_gjb1_sox10 borrows from the MPZ enhancer for its "
        "own SOX10 contact, so the two targets differ by element "
        "supply rather than by an assumed affinity. Assumed: only "
        "unphosphorylated SOX10 binds, which is l05_sox10's own "
        "limiting case for its MITF-PAX3 occupancy; the Thr240 and "
        "Thr244 forms wait off DNA there and do so here too."
    )
    factor: Stock = reads_amount(U)
    element: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=capture * factor * element,
        per_cycle=[spend(1, factor), spend(1, element), form(1, occupied)],
        publish_extent=True,
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, factor), form(1, element)],
    )


class EffectiveReceptorSupply(Component):
    """One lumped step from an occupied element to a surface receptor."""

    source = (
        "Assumed, and the replaceable part of this module: one "
        "effective 0.1/T production of surface EDNRB per occupied "
        "element, lumping transcription, translation, SEC61 insertion "
        "and surface delivery, with the element retained so it keeps "
        "producing. The 0.1/T is the house slow-process value, used "
        "here because no step in the chain is resolved and nothing in "
        "PMID 15170213 times any of them; it is the first number to "
        "replace, and the proper replacement is the resolved route of "
        "l04b_gjb1_sox10 rather than a better guess at this one. The "
        "lumping also means no ATP, GTP, amino acid or nucleotide cost "
        "is charged for the receptor, which is the clearest thing this "
        "limited case gets wrong: a run comparing energy budgets should "
        "not use it. l05_ednrb keeps the one supply declaration and the "
        "one allocation policy for the receptor pool; this is a "
        "production reaction into that pool, not a second supply term."
    )
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    output = parameter(0.1 / T, nonnegative=True)
    produce = cycle(
        rate=output * occupied,
        per_cycle=[form(1, product)],
        publish_extent=True,
    )


# Owned here: the element cohort and its occupied state. Nuclear SOX10
# stays with l05_sox10 and its allocation, the surface receptor with
# l05_ednrb and its supply and policy. No synthesis or degradation is
# declared for either stock: a promoter element is not a protein, and
# l05_sox10 already retires the factor. Both start at zero as a stated
# condition, not as an unknown; element plus occupied is conserved.
element = cell.stock(nucleus, "available_ednrb_sox10_element", U)
occupied = cell.stock(nucleus, "ednrb_element_sox10", U)
parts: tuple[Component, ...] = (
    EnhancerOccupancy(factor=sox10, element=element,
                      occupied=occupied).named("l02b_sox10_ednrb_occupancy"),
    EffectiveReceptorSupply(occupied=occupied,
                            product=receptor).named("l02b_sox10_ednrb_supply"),
)
# Each stock here is spent by one cycle only, binding for the free
# element and release for the occupied one, which the production step
# reads as a catalyst rather than spending, so neither needs an
# allocation policy.
start: dict[Stock, Quantity] = {element: 0 * U, occupied: 0 * U}
