"""BACH1 is the competing consumer of the partners NFE2L2 needs at ME1.

R-HSA-9761825, "NFE2L2 binds the ME1 gene", is already present in
runs.contributions.l04_nrf_me1: it spends one AcK-NFE2L2:small Maf pair
and one vacant element per occupied site, and its sibling
R-HSA-9761822 (IDH1) is in l04_nrf_idh1. The claim question asks which
free partner that leaves short. Two are shared across the whole response:
the free small Maf monomers (l07_chd6.mafk, l07_mafg.mafg), spent to make
every AcK-NFE2L2 pair, and the vacant elements themselves. This module
adds the repressor that competes for both, so those pools are limiting
against something rather than only against NFE2L2 branches.

Evidence
- Oyake et al., Mol Cell Biol 16, 6083 (1996). BACH1 (UniProt O14867) is
  a BTB-bZIP factor that heterodimerizes with MafK and binds the NF-E2 /
  Maf recognition element; in vitro binding and transfected cells.
- Dhakshinamoorthy, Jain, Bloom and Jaiswal, J Biol Chem 280, 16891
  (2005), "Bach1 competes with Nrf2 leading to negative regulation of the
  antioxidant response element (ARE)-mediated NQO1 gene expression and
  induction in response to antioxidants". Measured competition at the
  human NQO1 ARE, which is exactly the element l07_chd6 already carries,
  so the NQO1 branch here rests on direct evidence and the ME1 branch on
  the shared partner and the shared MARE footprint.
- Ogawa et al., EMBO J 20, 2835 (2001). Heme binds the BACH1 CP motifs
  and derepresses the Maf recognition element by inhibiting DNA binding.
  Suzuki et al., EMBO J 23, 2544 (2004) add CRM1-dependent nuclear export
  and Zenke-Kawasaki et al., Mol Cell Biol 27, 6962 (2007) heme-induced
  ubiquitination and degradation of BACH1.
- Hira et al., IUBMB Life 59, 542 (2007). Sub-micromolar heme affinity at
  the CP motifs. Not convertible here: the shared available_heme_b pool
  (l03_gower) is counted on the protein-scale U of globin assembly and is
  not calibrated to a concentration, so the half effect below is assumed,
  not measured, and is the first value to replace once heme is calibrated.

Measured, borrowed, assumed
- Measured: that BACH1 pairs with small Mafs, occupies the NQO1 ARE in
  competition with NFE2L2, and is released from the element by heme.
- Borrowed: the 1/(U T) association and 2 T residence of
  l07_chd6.NqoContact and NqoSite, taken unchanged so that partner and
  element competition, not a fitted affinity difference, drives the
  comparison. A BACH1:MafK versus NFE2L2:MafK affinity difference is
  reported but is not resolved into these scales.
- Assumed: 0.05 U constitutive free nuclear BACH1, a replaceable fraction
  of the 1 U reference cohort. Published BACH1 copy numbers are not
  resolved into a free nuclear fraction, so this is a placeholder, not a
  measurement. 0.1 U heme half effect and a fourfold maximum release gain.
  0.005 U/T supply against 0.1/T loss of free BACH1 only, the l10_me1
  maturation convention, standing in for BACH1 translation and basal
  turnover, which no module owns; the pair holds the free pool near its
  0.05 U start when nothing sequesters it, and loss is kept off the bound
  states as l07_chd6 keeps it off bound CHD6.

What changes over time and what another component sees
Each BACH1:small Maf pair removes one free MAFG or MAFK from the pool that
l07_chd6 and l07_mafg spend to make AcK-NFE2L2 pairs, so fewer pairs reach
every element those pairs serve: NQO1 (l07_chd6, l07_mafg), ME1
(l04_nrf_me1), IDH1 (l04_nrf_idh1), G6PD (l10_g6pd_bre), TKT (l10_tkt_are)
and TALDO1 (l10_taldo1_are). Each repressed element additionally takes one
vacant site away from the NFE2L2 branches at that gene and produces no
template, since no MNTTemplate reads the repressed state. Through
l04_nrf_me1 that lowers ME1 message and assembly-competent chains
(l03_me1_assembly), and so the malate and NADP+ consumed and the pyruvate,
CO2 and NADPH formed by l10_me1.MalicDecarboxylation; through l07_chd6 it
lowers NQO1 message and the induction of the single NQO1 supply.
Material is accounted for in both directions: every occupied element
returns its pair and its site on release, every pair returns BACH1 and its
small Maf, and the repressor is retained rather than consumed.

Heme is the cell-state input that makes the effect conditional. With
available_heme_b near zero the repressor stays on the elements; raising it
accelerates release and returns BACH1, small Maf and the vacant sites to
the NFE2L2 branches. Heme is read and not spent, which matches
derepression by binding rather than by catalysis, and so needs no
allocation policy of its own.

Shared-state repairs made at their source for this change, both one line
in the owner's file: l07_mafg.py now shares free_mafg and l07_chd6.py now
shares free_mafk and nqo1_site. nqo1_site already had two spenders, the
MAFK and MAFG NqoSite branches, and no policy; me1_inducible_site already
carries Access in l04_nrf_me1, its owner.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_nrf_me1 as m, l07_chd6 as k, l07_mafg as g
from runs.contributions.l03_gower import heme
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BachMafPair(k.NqoContact):
    source = (
        "Oyake et al., Mol Cell Biol 16, 6083 (1996). Borrow the NQO1 "
        "1/(U T) association and 2 T residence for either small Maf "
        "paralog. No paralog preference is inferred."
    )


class BachElement(Component):
    source = (
        "Dhakshinamoorthy et al., J Biol Chem 280, 16891 (2005) for ARE "
        "competition with NFE2L2 and Ogawa et al., EMBO J 20, 2835 (2001) "
        "for heme release. Borrow the open-chromatin gating, 1/(U T) "
        "association and 2 T residence of l07_chd6.NqoSite. One release "
        "term absorbs inhibited DNA binding, CRM1-dependent export and "
        "heme-induced degradation together, so this branch retires no "
        "BACH1 and consumes no heme; separating export from degradation "
        "would need a cytosolic BACH1 state this model does not have. The "
        "half effect is assumed because available_heme_b is not calibrated "
        "to a concentration."
    )
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(4, nonnegative=True)
    half = parameter(0.1 * U, nonnegative=True)
    occupy = cycle(
        rate=association * free * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, free), spend(1, vacant), form(1, bound)],
    )
    derepress = cycle(
        rate=release * bound * (1 + gain * ligand / (half + ligand)),
        per_cycle=[spend(1, bound), form(1, free), form(1, vacant)],
        publish_extent=True,
    )


bach1 = cell.stock(nucleus, "free_bach1", U)
with_mafk = cell.stock(nucleus, "bach1_mafk", U)
with_mafg = cell.stock(nucleus, "bach1_mafg", U)
repressed = me1_mafk, me1_mafg, nqo1_mafk, nqo1_mafg = tuple(
    cell.stock(nucleus, key, U) for key in (
        "me1_element_bach1_mafk", "me1_element_bach1_mafg",
        "nqo1_element_bach1_mafk", "nqo1_element_bach1_mafg",
    )
)
parts: tuple[Component, ...] = (
    # One free small Maf per pair, taken from the same pools l07_chd6 and
    # l07_mafg spend for AcK-NFE2L2. Reversible, so a released repressor
    # hands the partner back rather than destroying it.
    BachMafPair(reader=bach1, free=k.mafk, bound=with_mafk).named("l06b_bach1_mafk_pair"),
    BachMafPair(reader=bach1, free=g.mafg, bound=with_mafg).named("l06b_bach1_mafg_pair"),
    # The claim's element, owned and allotted by l04_nrf_me1, and the
    # measured NQO1 element owned by l07_chd6. Either paralog pair can
    # occupy either footprint; neither occupied state feeds a template.
    *(
        BachElement(free=pair, vacant=vacant, bound=held, opened=ac.opened,
                    closed=ac.closed, ligand=heme).named(label)
        for pair, vacant, held, label in (
            (with_mafk, m.site, me1_mafk, "l06b_bach1_mafk_me1_element"),
            (with_mafg, m.site, me1_mafg, "l06b_bach1_mafg_me1_element"),
            (with_mafk, k.site, nqo1_mafk, "l06b_bach1_mafk_nqo1_element"),
            (with_mafg, k.site, nqo1_mafg, "l06b_bach1_mafg_nqo1_element"),
        )
    ),
    # Free BACH1 is drawn on by both pairings and each pair by both
    # elements, so each needs a finite shared allocation. Declared here
    # because this module owns these three stocks.
    *(
        RemodelerAccess(pool=pool).named(f"l06b_bach1_access_{i}")
        for i, pool in enumerate((bach1, with_mafk, with_mafg))
    ),
    synthesis(bach1, 0.005 * U / T, source=(
        "Assumed. No module translates BACH1; this lumps translation, "
        "nuclear arrival and maturation, and holds the free pool near its "
        "0.05 U start against the loss below."
    )),
    degradation(bach1, 0.1 / T, source=(
        "Borrow the 10 T free nuclear lifetime used for CHD6 in l07_chd6. "
        "Loss stays on free BACH1; bound states are protected, and the "
        "separate heme-induced degradation of Zenke-Kawasaki et al. is "
        "absorbed into BachElement.derepress."
    )),
)
# At equal AcK-NFE2L2, compare a cell with constitutive BACH1 against one
# without, and at fixed BACH1 compare available_heme_b from 0 to 1 U.
# Follow free MAFG and MAFK, the AcK-NFE2L2 pairs, occupancy at both
# elements, ME1 message and chains, and the malate, NADP+, pyruvate and
# NADPH of l10_me1. Count each repressed element once toward its gene's
# site balance and once toward its pair, and each pair toward BACH1 and
# the small Maf it holds.
start: dict[Stock, Quantity] = {bach1: 0.05 * U, with_mafk: 0 * U, with_mafg: 0 * U,
                                **{s: 0 * U for s in repressed}}
