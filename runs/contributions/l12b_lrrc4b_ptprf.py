"""LRRC4B (NGL-3) takes apposed LAR-family phosphatase sites, and a
contact that forms there holds PSD-95 away from the other ligands.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q9NT99 (UniProtKB 2026_04, LRRC4B): synaptic adhesion protein, membrane,
single-pass, presynaptic cell membrane; GO:0098632 cell-cell adhesion
mediator activity and GO:0051965 positive regulation of synapse assembly
are both inferred-by-ancestor, with no experiment, partner or site, and
the related Reactome event is a pathway title. The two primary records
below supply the partner the codes do not name.

PMID 19252495 (Woo et al. 2009, Nat Neurosci 12:428-437; cultured
neurons and binding assays): trans-synaptic adhesion between NGL-3,
which is LRRC4B, and LAR (PTPRF) regulates the formation of excitatory
synapses. PMID 20139422 (Kwon, Woo, Kim, Kim, Kim 2010, J Biol Chem
285:13966-13978) resolves the sites: NGL-3 adheres to LAR, PTPdelta and
PTPsigma through specific domains, so the LAR-family ectodomain is the
apposed partner and the receptor-phosphatase family, not one member, is
what the contact can find.

What is coded
-------------
The limiting item is the apposed LAR-family ectodomain site, kept as an
external contact boundary with no dynamics for the second cell, the same
treatment the apposed NLGN1 sites of l02_nrxn2 and the opposed netrin-G1
sites of l12_lrrc4c get. One surface LRRC4B takes one site; the contact
that forms then holds one PSD-95 from the pool l12_scribble owns.

What another component sees is that PSD-95: one held here is not free
for NR2B retention in l08_dlg4, the neuroligin contacts of
l01_nlgn1_dlg4, the LRRTM2 contacts of l06_lrrtm2_dlg4, NGL-1 in
l12_lrrc4c, ABR in l01_abr, MPP2 in l12b_mpp2_dlg4 or palmitoylation in
l11_zdhhc15. As in those arms, a contact carrying PSD-95 must lose it
before the contact can part, so retention also lengthens the contact and
holds the receptor and the apposed site with it.

Approximations, stated
----------------------
Measured: the trans partner and that the two faces adhere through
specific domains. Neither record gives an affinity or a rate, so the
whole contact is the NetrinContact class of l12_lrrc4c, rates unchanged
- 1/(U T) association, the family's PSD-95 encounter and 4 T residence -
so the NGL-1 and NGL-3 arms compete for PSD-95 on equal terms rather
than on an invented affinity difference.

Assumed, and borrowed within the family: the PSD-95 arm. The two records
here are about the ectodomain partner; the C-terminal PDZ-binding motif
shared across the NGL proteins, and the retention l12_lrrc4c already
assumes for NGL-1, are what carry it. If LRRC4B turns out to prefer
another PDZ scaffold, this arm is the part to replace, not the contact.

Not a repeat of l12_lrrc4c: that module's receptor is NGL-1 against
opposed netrin-G1 sites, and it cites LAR only as a cis partner of
presynaptic netrin-G1. The contact here is the trans NGL-3 to LAR-family
adhesion of the two records above, with a different receptor and a
different apposed budget; only the PSD-95 arm is shared, which is the
competition this module is for.

Assumed: one LRRC4B per site and one PSD-95 per contact. The three
LAR-family phosphatases of PMID 20139422 are pooled into one apposed
site budget, since this cell distinguishes none of them and the record
reports adhesion to all three. Both faces of the synapse sit in one
compartment, as elsewhere in this cell.

Unknown, not zero: no surface LRRC4B and no apposed sites by default,
and no translation or turnover for the protein, which no module here
owns. The record's presynaptic assignment is kept in the naming only;
nothing in this cell distinguishes the two faces.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_lrrc4c import NetrinContact
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LarContact(NetrinContact):
    source = (
        "PMID 19252495 and PMID 20139422: trans adhesion between NGL-3 "
        "and the LAR family, through specific domains, with no affinity "
        "or rate reported. Rates are the l12_lrrc4c values unchanged. "
        "One LRRC4B per apposed site, one PSD-95 per contact, and the "
        "three phosphatases pooled into one site budget. The PSD-95 arm "
        "is borrowed from the NGL-1 arm, not measured for LRRC4B."
    )


receptor, opposed, contact, retained = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_lrrc4b", "apposed_lar_family_sites",
        "lrrc4b_lar_trans", "lrrc4b_lar_dlg4",
    )
)
# dlg4 keeps its one policy with its owner l12_scribble. Each stock here
# has a single drawer inside the one contact component, as in
# l12_lrrc4c, so none needs a policy of its own.
parts: tuple[Component, ...] = (
    LarContact(receptor=receptor, opposed=opposed, contact=contact,
               scaffold=dlg4, retained=retained).named("l12b_lrrc4b_lar_contact"),
)
# At equal LRRC4B vary the apposed sites and compare PSD-95 left for the
# neuroligin, LRRTM2 and NGL-1 contacts and for NR2B. Contact and
# retained each hold one receptor and one apposed site, and retained one
# PSD-95; count it once in the DLG4 balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
