"""LXR with the NRIP1 cofactor set adds an LXRE arm to the FASN gene.

Reactome R-HSA-9028533 (release 99, nucleoplasm): NR1H2 or NR1H3
with NRIP1 bind the FASN gene. Measured:
- Joseph et al. 2002 (J Biol Chem 277:11019, PMID 11790787): direct
  and indirect mechanisms for regulation of fatty acid synthase gene
  expression by liver X receptors.
- Herzog et al. 2007 (Mol Endocrinol 21:2687, PMID 17684114): NRIP1
  is required for liver X receptor to regulate hepatic lipid and
  glucose metabolism.
Neither abstract gives an element position, occupancy, fold change
or rate.

A second element on a gene the cell already has. l07_med17 carries
the FASN gene as a USF1-resident site docked by S53-phosphorylated
MED17, and its induced message drives the apo FASN dimer supply of
l02_fasn through a saturating control. This file adds the LXRE arm,
writing into that same induced message, so the existing control
carries it to the enzyme with no second supply. The MED17 arm is
untouched.

Both of Joseph's mechanisms are now present. The direct one is this
element. The indirect one runs through SREBP-1c, which the LXRE arm
of l04_srebf1_lxr supplies: LXR raises the SREBF1 transcript, the
mature SREBP1 of l07_srebp1_release follows, and that factor drives
the lipogenic programme. The two arms share the same receptor and
cofactor pools, so they compete even as they act in the same
direction.

Reused stocks and classes. Available LXR alpha is the pool of
l04_mir613 and the cofactor is the PGC-1alpha with NRIP1 set of
l07_srebf1, whose one policy was added there with the SREBF1 arm.
The binding, cofactor and output classes are those of
l04_srebf1_lxr, unchanged: the event is the same complex on another
gene, so nothing about the contact differs.

Which partner limits, and what sees it. As at SREBF1, LXR alpha
limits below the cofactor supply and the cofactor set above it, and
each element occupied withholds its partner from the ABCA1 hold, the
UGT1A3 and ABCG1 elements, the SREBF1 LXRE and RORA exchange.
Downstream, more induced FASN message raises the supply of apo FASN
dimers, so more demand on AASDHPPT for phosphopantetheine, more
acetyl and malonyl loading in l05_acetyl_acp, and more palmitate for
ACSL1. Sum the vacant, occupied and coactivated states for the
element.

Assumed. As in l04_srebf1_lxr: one receptor and one cofactor set per
element, the 0.001 U background locus weight, open-dependent
1/(U T) encounter with 2 T residence, no ligand gate, and silence
without the cofactor as an upper bound on the measured requirement.
NR1H2 and RXRB have no pools of their own and the single LXR alpha
pool stands for the alternatives, unknown rather than zero.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_med17 as gene, transcription as tx
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_srebf1_lxr import CofactorJoining, LxreBinding, LxreOutput
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebf1 import cofactors
from runs.nuclear_inventory import cell, nucleus

vacant, occupied, coactivated = states = tuple(cell.stock(nucleus, key, U) for key in (
    "fasn_lxre", "fasn_lxr_rxr", "fasn_lxr_nrip1_set",
))
# LXR alpha keeps its one policy in l04_mir613, the cofactor set its
# own in l07_srebf1, and the induced FASN message its decay and supply
# control in l07_med17. Release and cofactor joining draw the occupied
# element, owned here; the coactivated state is drawn only by release.
parts: tuple[Component, ...] = (
    LxreBinding(free=lxr, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l04_fasn_lxr_binding"),
    CofactorJoining(reader=cofactors, free=occupied,
                    bound=coactivated).named("l04_fasn_lxr_cofactor"),
    LxreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=coactivated, message=gene.message).named("l04_fasn_lxre_output"),
    RemodelerAccess(pool=occupied).named("l04_fasn_lxr_access"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U, coactivated: 0 * U}
