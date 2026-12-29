"""Inversin's IQ domain takes calmodulin, which frees NPHP5 for the
CEP290 gate, and the same cytoplasmic pool finally supplies the ciliary
inversin patch.

What the record supports for this pair, and what it does not. UniProt
Q9Y283 SUBUNIT lists an IQCB1 interaction tagged to PubMed:21565611
(Sang 2011 Cell 145:513, an affinity-proteomic map of the
NPHP-JBTS-MKS network) and says in the entry itself that the
interaction likely requires additional interactors. The three PMIDs in
this assignment are about something else: 12872123 is the INVS
nephronophthisis-2 mutation paper, 15852005 the Wnt switch through
DVL1 degradation, 18371931 the NPHP3 loss-of-function work. So no
direct INVS-IQCB1 bond and no consequence of such a bond is supported,
and none is modelled here. What both proteins do share, measured on
each side, is a calmodulin-binding IQ module, and in this cell that is
a genuinely contested quantity, so that is the route followed.

Measured, each side separately. INVS: Morgan 2002 Hum Genet 110:377
found a highly conserved IQ calmodulin-binding domain in the lysine-
rich region and a second IQ domain in the C-terminus, with calmodulin
recovered in about a third of positive yeast two-hybrid clones and the
interaction confirmed by immunoprecipitation. That work is on the
mouse inv gene product with orthologue sequence comparison, so the
contact is borrowed into human INVS on conservation, which is what
UniProt Q9Y283 does in its own SUBUNIT block. IQCB1: calmodulin
binding is measured in PubMed:15723066 and already modelled in
runs.contributions.l01_iqcb1.

What changes over time: cytoplasmic inversin takes up apo-calmodulin
reversibly, and separately passes one way into the ciliary patch.

What another component sees, by stock:

* runs.contributions.l02_msra owns the repaired calmodulin pool and
  runs.contributions.l01_mylk2 owns its allocation, as l01_iqcb1's own
  note says. Calmodulin held on inversin is calmodulin that cannot sit
  on NPHP5. Because l01_iqcb1 requires calmodulin to come off NPHP5
  before runs.contributions.l11_nphp5 can capture it on CEP290, the
  sign here is the interesting one: more inversin means less
  calmodulin-blocked NPHP5, so more transition-zone NPHP5 and more
  BBS2 entering the cilium. The same draw competes with the
  IQUB:calmodulin complex of runs.contributions.l12b_rsph3_iqub and
  with the Ca4-calmodulin route of l01_mylk2.
* runs.contributions.l01_nphp3_invs owns the ciliary inversin patch and
  started it at zero with no producer at all, so its ANKS6-NEK8
  assembly and NPHP3 retention had no supply. The cytoplasmic pool
  declared here is that producer, which makes inversin supply the
  ceiling on that whole proximal route. This follows l12b_rsph3_iqub,
  which did exactly this for ciliary IQUB and l12_iqub.
* runs.contributions.l01_cardiac owns cytosolic calcium. It is read and
  not consumed, as l01_iqcb1 and l12b_rsph3_iqub both do.

Reconciling the two reported locations. The record gives INVS as
cytoplasmic and IQCB1 as centrosomal. The calmodulin contact is placed
in the cytoplasm, where the traceable calmodulin cohort is and where
the record puts inversin; the ciliary patch keeps its own compartment
in l01_nphp3_invs and is reached by the one-way passage below, not by
reading across compartments.

Conditional on the relevant cell state: the contact is written as a
resting-calcium effect, one at zero calcium and one half at 1 U, the
form l12b_rsph3_iqub uses for IQUB and l01_iqcb1 before it, because an
IQ motif is the apo-calmodulin binding form. Raised cytosolic calcium
therefore blunts the whole arm without changing its direction. Supply
is zero by default, so none of this runs unless a run asks for it.

Suggested comparison, once runs are enabled again: with the ciliary
cohort of l11_nphp5 supplied, hold calmodulin and NPHP5 fixed and give
cytoplasmic inversin at 0, 0.5 and 1 U; read held calmodulin,
calmodulin-blocked NPHP5, transition-zone NPHP5, ciliary BBS2 and the
inversin patch with its ANKS6-NEK8 assembly. Then repeat at raised
calcium, which should blunt it. The DVL1 degradation arm of PMID
15852005 is a separate, unimplemented mechanism and nothing here
stands in for it. Nothing here predicts a left-right or kidney
outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_nphp3_invs import patch
from runs.contributions.l02_msra import repaired
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_rsph3_iqub import ApoCalmodulinContact, CiliaryDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InversinIqContact(ApoCalmodulinContact):
    """One apo-calmodulin per inversin IQ module, returned on release."""

    source = (
        "Reuses l12b_rsph3_iqub.ApoCalmodulinContact unchanged, "
        "including its 1/(U T) association borrowed from l01_armc2, "
        "its 2 T dwell, and its 1 U/(1 U + calcium) resting-calcium "
        "factor; only the source note differs, so the two IQ proteins "
        "compete for calmodulin on equal assumed terms and any "
        "difference comes from supply rather than from an affinity "
        "nobody measured. The inherited field name iqub reads oddly "
        "here and is kept rather than forked, because forking the "
        "class would make a parallel copy of the same contact. "
        "Measured, Morgan 2002 Hum Genet 110:377 (mouse inversin, "
        "yeast two-hybrid and immunoprecipitation): a conserved IQ "
        "calmodulin-binding domain binds calmodulin. Borrowed into "
        "human INVS on sequence conservation, as UniProt Q9Y283 does. "
        "No affinity, rate or residence time is reported there, so "
        "none is taken. Assumed: one effective calmodulin per inversin "
        "even though the entry describes two IQ domains, which is the "
        "same one-site-per-unit choice l12b_rsph3_iqub made; what that "
        "absorbs is the second site and any cooperativity between "
        "them. Calmodulin is returned whole on release."
    )


class PatchDelivery(CiliaryDelivery):
    """One-way passage of free inversin into the ciliary patch."""

    source = (
        "Reuses l12b_rsph3_iqub.CiliaryDelivery and its 1/T passage, "
        "borrowed there from l01_akap14, for the same reason: "
        "l01_nphp3_invs starts its patch at zero with no supply. One "
        "way only, because l01_nphp3_invs already returns inversin to "
        "its own patch when ANKS6-NEK8 dissociates, and a return leg "
        "here would be a second claim on a pool that carries no "
        "allocation policy. Only free inversin passes: calmodulin-bound "
        "inversin must release first, which is an assumption and not a "
        "measured order."
    )


invs = cell.stock(cytosol, "cytoplasmic_invs", U)
held = cell.stock(cytosol, "invs_calmodulin", U)
parts: tuple[Component, ...] = (
    # Three claims fall on the cytoplasmic pool, calmodulin binding,
    # ciliary passage and its own loss, so it gets the one allocation
    # policy of its owner. The complex is spent only by its own
    # release. Calmodulin, calcium and the ciliary patch keep their
    # owners, l02_msra with l01_mylk2, l01_cardiac and l01_nphp3_invs.
    Access(pool=invs).named("l02b_cytoplasmic_invs_access"),
    InversinIqContact(iqub=invs, cam=repaired, ca=calcium,
                      held=held).named("l02b_invs_calmodulin_contact"),
    PatchDelivery(outside=invs, inside=patch).named("l02b_invs_patch_delivery"),
    synthesis(invs, 0 * U / T,
              source="No INVS translation in the cell yet. Optional cytoplasmic pulse for the "
                     "conditional ciliated cohort; this is the ceiling on the l01_nphp3_invs "
                     "proximal route, so a run that wants that route sets it. Zero is a stated "
                     "starting condition, not an unknown."),
    degradation(invs, 0.05 / T,
                source="No measured INVS half-life. Borrow the 20 T free lifetime l12b_rsph3_iqub "
                       "gives free IQUB, itself from l01_armc2 and l01_mylk2 for free assembly "
                       "factors. Calmodulin-bound and delivered inversin are not retired here."),
)
# One inversin is counted across the cytoplasmic pool, the calmodulin
# complex and whatever l01_nphp3_invs holds in the cilium; one
# calmodulin in the complex.
start: dict[Stock, Quantity] = {invs: 0 * U, held: 0 * U}
