"""LXR with the NRIP1 cofactor set adds an LXRE arm to the SREBF1 gene.

Reactome R-HSA-9028525 (release 99, nucleoplasm): NR1H2 or NR1H3
with NRIP1 bind the SREBF1 gene. Measured:
- Yoshikawa et al. 2001 (Mol Cell Biol 21:2991, PMID 11287605):
  liver X receptor with retinoid X receptor activates the sterol
  regulatory element-binding protein 1c gene promoter.
- Herzog et al. 2007 (Mol Endocrinol 21:2687, PMID 17684114): the
  nuclear receptor cofactor RIP140 (NRIP1) is required for liver X
  receptor to regulate hepatic lipid and glucose metabolism.
Neither abstract gives an element position, an occupancy, a fold
change or a rate.

A second element on a gene the cell already has. l07_srebf1 carries
the SREBF1 gene with a RORE bound by RORA and coactivated by p300,
whose transcript becomes the ER precursor that SCAP loads, INSIG1
retains and COPII exports, ending in the mature SREBP1 of
l07_srebp1_release. This file adds the LXRE arm of the same gene,
writing into the same transcript, as l04_npas4_bdnf does for BDNF
promoter I. The RORE arm is untouched.

Reused stocks. Available LXR alpha is the pool of l04_mir613, shared
with the ABCA1 corepressor hold, the UGT1A3 element and the ABCG1
element, with its one policy there. The cofactor is the PGC-1alpha
with NRIP1 set of l07_srebf1: NRIP1 has no pool of its own in this
cell, so that set stands for it, and the set is also what RORA
exchange draws on. RXR is implicit and permissive, as at the other
LXR elements.

Model. One LXR alpha takes a supplied LXRE at the open-chromatin
scale. One cofactor set then joins the occupied element, and only
that coactivated state transcribes, at the background completion
share: the requirement is Herzog's, that LXR needs this cofactor to
act. Both partners return on release.

Which partner limits, and what sees it. Both are conditional and
start absent. Below the cofactor supply LXR alpha limits, and each
element occupied is one receptor withheld from the ABCA1 hold, the
UGT1A3 element and the ABCG1 element; above it the cofactor set
limits, and each is one withheld from RORA exchange, so the RORE arm
of the same gene and the ARNTL sets see less. Downstream, more SREBF1
transcript means more ER precursor, more SCAP loaded and INSIG1
retained, and so more mature SREBP1 for the LDLR promoter and for the
sterol genes it drives. Since this cell gives LXR alpha its ligand
through the same oxysterols that the ABCG1 element reads, a sterol
pulse now raises both cholesterol efflux and the lipogenic
transcript, which is the arrangement the two papers describe. Sum
the vacant, occupied and coactivated states for the element.

Assumed. One receptor and one cofactor set per element, the 0.001 U
background locus weight, and the open-dependent 1/(U T) encounter
with 2 T residence used at the other LXR elements. No ligand gate is
applied here, unlike the ABCG1 element: Yoshikawa's activation is
reported for the receptor pair, and the ligand dependence of this
element is not resolved, so the gate would add a direction the
abstract does not give. Treating the uncoactivated element as silent
is an upper bound on the measured requirement. NR1H2 (LXR beta) and
RXRB have no pools of their own, so the single LXR alpha pool stands
for the alternatives: unknown, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_srebf1 as gene, transcription as tx
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class LxreBinding(PromoterBinding):
    source = (
        "R-HSA-9028525; PMID 11287605: LXR with RXR activates the "
        "SREBP-1c promoter. One LXR alpha per element, RXR implicit. "
        "Borrow the open-dependent 1/(U T) encounter and 2 T residence "
        "used at the other LXR elements."
    )


class CofactorJoining(Coactivation):
    source = (
        "PMID 17684114: NRIP1 is required for LXR to regulate hepatic "
        "metabolism. One PGC-1alpha:NRIP1 set per occupied element, the "
        "set standing for NRIP1. Assume the 1/(U T) contact and 2 T "
        "residence of other coactivator contacts."
    )


class LxreOutput(MNTTemplate):
    source = (
        "PMIDs 11287605 and 17684114, direction only. The coactivated "
        "element takes the l04_mnt completion share and the element "
        "without its cofactor writes nothing."
    )


vacant, occupied, coactivated = states = tuple(cell.stock(nucleus, key, U) for key in (
    "srebf1_lxre", "srebf1_lxr_rxr", "srebf1_lxr_nrip1_set",
))
# LXR alpha keeps its one policy in l04_mir613 and the SREBF1 message
# its decay and translation in l07_srebf1. The cofactor set gains a
# second draw here, so its one policy is added in its owner's file,
# l07_srebf1. Release and cofactor joining draw the occupied element,
# owned here; the coactivated state is drawn only by its release.
parts: tuple[Component, ...] = (
    LxreBinding(free=lxr, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l04_srebf1_lxr_binding"),
    CofactorJoining(reader=gene.cofactors, free=occupied,
                    bound=coactivated).named("l04_srebf1_lxr_cofactor"),
    LxreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=coactivated, message=gene.message).named("l04_srebf1_lxre_output"),
    RemodelerAccess(pool=occupied).named("l04_srebf1_lxr_access"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U, coactivated: 0 * U}
