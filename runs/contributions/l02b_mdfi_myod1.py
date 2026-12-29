"""MDFI holds the free MyoD1 monomer too, so fewer MyoD1:HEB dimers form
and the ones it holds also escape atrogin.

The step behind the signed edge, and the gap it fills.
runs.contributions.l01_mdfi_myog already writes this mechanism from the
same record, PMID 8797820 (Chen 1996 Cell 86:731, I-mf associating with
members of the MyoD family and blocking their DNA binding): MDFI takes
the free myogenic bHLH factor before its E-protein pairing, so fewer
productive heterodimers form. That module states what it left out, in
its own words, as "its action on the other myogenic factors, which have
their own pools", and calls those unknowns rather than zeros. MyoD1 is
the factor the record is actually named for and it has its own pool
here, so this module is that named gap closed, on the same reading,
with the same contact class and the same MDFI pool rather than a second
copy of either.

Measured, PMID 8797820: I-mf associates with members of the MyoD family
and blocks their DNA binding, holding them out of productive
heterodimers; it also retains its partners in the cytoplasm. Borrowed
rather than measured here: nothing new. The one thing this module adds
over its sibling is that the factor is MyoD1, which is the family
member the record studied, so the borrowing is shorter than it was for
myogenin.

What changes over time: nuclear MDFI and free MyoD1 pair reversibly,
and both come back when the complex lets go.

What another component sees, by stock:

* runs.contributions.l12_myod1 owns the free MyoD1 monomer and its
  allocation. Its own pairing with free TCF12-beta draws on the same
  pool, so MyoD1 held by MDFI is MyoD1 that does not become a competent
  dimer. That dimer is read by runs.contributions.l05_mir206 for the
  MIR206 promoter and its pri-miR-206 output and by
  runs.contributions.l12b_cdk4_myod1 for the CDK4-competent dimer, so
  both fall. This is the downstream partner change the assignment asks
  for, and it reaches a transcript rather than stopping at the dimer.
* runs.contributions.l01b_fbxo32_myod1 spends the same free monomer to
  tag it for the proteasome through atrogin. So MDFI occupancy does two
  things at once: it lowers dimer formation and it shields the monomer
  from that degradation route, which lengthens MyoD1's effective life
  while lowering its activity. Neither effect is asserted; both follow
  from counting each monomer once.
* runs.contributions.l01_mdfi_myog owns the nuclear MDFI pool, its one
  allocation policy, its supply and its only loss. MDFI holding MyoD1
  is MDFI not holding myogenin, so the two factors now compete for one
  inhibitor, which is what a family inhibitor should do and what that
  module could not show with one partner. Nothing about its myogenin
  arm changes and no second MDFI pool is declared.

Two readings, and which this is. l01_mdfi_myog notes that the block
could instead strip assembled dimers, and says that term belongs beside
its own if it is shown. This module takes the same first reading, on
the free monomer, for the same reason: it leaves the existing pairing
untouched. The record's cytoplasmic retention of partners is also still
not modelled, because this cell keeps both factors nuclear, and that
stays an unknown rather than a zero.

Conditional on the relevant state: nothing runs without nuclear MDFI
and free MyoD1, and both are supplied only by a run that wants the
myogenic cohort. Myotube context in the record; nothing here is
conditional on a myogenic marker, which is a limitation shared with the
sibling module.

Suggested comparison, once runs are enabled again: at fixed free MyoD1,
free myogenin and TCF12-beta, vary MDFI and read both held complexes,
the competent MyoD dimer, pri-miR-206, the CDK4-competent dimer and the
atrogin-tagged monomer, so the split of one inhibitor between two
factors and the shielding effect are both visible. Nothing here
predicts myotube formation.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mdfi_myog import MyogenicBlock, mdfi
from runs.contributions.l12_myod1 import chain
from runs.nuclear_inventory import cell, nucleus


class MyodBlock(MyogenicBlock):
    """One MyoD1 monomer per MDFI, returned on release."""

    source = (
        "Reuses l01_mdfi_myog.MyogenicBlock unchanged, including its "
        "1/(U T) encounter and 2 T residence borrowed from the "
        "l12_tgfb1i1 inhibitor scale, so blocking and the MyoD1:HEB "
        "pairing of l12_myod1 are comparable at unit inputs and the "
        "two factors are blocked on identical terms. Measured, PMID "
        "8797820: I-mf associates with MyoD family members and blocks "
        "their DNA binding. No affinity, rate or stoichiometry is "
        "reported there, so none is taken. Assumed, as in the sibling "
        "module: 1:1 binding, the bound factor inert, and inhibition "
        "as occupancy rather than a changed affinity for the "
        "E-protein. MyoD1 is the family member the record studied, so "
        "unlike the myogenin arm nothing is borrowed across factors "
        "here."
    )


# Owned here: the held complex only. Nuclear MDFI keeps its owner
# l01_mdfi_myog, with its policy, supply and single loss term, and free
# MyoD1 keeps l12_myod1 and its monomer policy, under which this binding
# competes with TCF12-beta pairing and with the atrogin route of
# l01b_fbxo32_myod1. No synthesis or degradation is declared here: a
# second loss on either partner would duplicate one that exists, and a
# MDFI holding a factor is protected in the sibling module's accounting,
# which this follows. The held state has one route out, release, so it
# needs no allocation policy. Zero is a stated starting condition.
held = cell.stock(nucleus, "mdfi_myod1", U)
parts: tuple[Component, ...] = (
    MyodBlock(inhibitor=mdfi, partner=chain, bound=held).named("l02b_mdfi_holds_myod1"),
)
# One MDFI is counted across the nuclear pool, this complex and the
# myogenin complex; one MyoD1 across the free monomer, this complex, the
# competent dimer and the atrogin-tagged states.
start: dict[Stock, Quantity] = {held: 0 * U}
