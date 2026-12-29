"""Q8N2Q7 NLGN1 and P78352 DLG4 (PSD-95). The step behind the reported
positive effect is PDZ binding: the NLGN1 carboxy terminus binds the
third PDZ domain of PSD-95, so an engaged neuroligin retains PSD-95 at
the contact. What changes for PSD-95's partners is availability: a
PSD-95 held here is not free for NR2B retention (l08_dlg4), LRRTM2
contacts (l06_lrrtm2_dlg4), NGL-1 (l12_lrrc4c), ABR (l01_abr), MPP2
(l12b_mpp2_dlg4) or palmitoylation (l11_zdhhc15).

PMID 9278515 (Irie 1997, Science; rat brain and recombinant domains):
PSD-95 binds the cytoplasmic tail of neuroligin-1 through PDZ3, and
neuroligins are presented as a link between the postsynaptic scaffold
and presynaptic neurexin. The other records (PMIDs 11937501, 18923512,
30864948) are later interaction and synapse-organization reports.
A signed database edge is not used on its own: this file rests on the
PDZ3 contact of the cited record.

Demonstrated: the PDZ3 to NLGN1 tail contact. Assumed: one PSD-95 per
engaged contact, the rates, and that stable retention needs trans
engagement, so PSD-95 is recruited to neurexin-bound neuroligin and
not to free NLGN1 sites. That last point is the assumption
l06_lrrtm2_dlg4 and l12_lrrc4c already make for their own ligands, and
the rates are theirs unchanged, so the three adhesion ligands compete
for PSD-95 on equal terms.

Covered here: the NRXN2 contact of l02_nrxn2 and both NRXN1-beta
contacts of l02_cask, plain and tail-phosphorylated, since the
neuroligin tail is the same in all three. A contact carrying PSD-95
must lose it before the contact can part, so retained contacts last
longer and less neurexin returns. Both faces of the synapse sit in one
compartment, as elsewhere in this cell. Off until contacts are made.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_cask import contact, phospho_contact
from runs.contributions.l02_nrxn2 import occupied
from runs.contributions.l06_lrrtm2_dlg4 import ContactRetention
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuroliginRetention(ContactRetention):
    source = (
        "PMID 9278515 gives the PDZ3 contact, no affinity. The "
        "l06_lrrtm2_dlg4 values unchanged: 1/(U T) association and "
        "4 T residence, the scale l08_dlg4 and l12_lrrc4c use for "
        "PSD-95 on a PDZ ligand."
    )


# Owned here: the three PSD-95-retaining contact states. Free PSD-95
# keeps its owner, l12_scribble, and the contacts keep theirs,
# l02_nrxn2 and l02_cask; each contact gained a second consumer here,
# so each got its one policy in its owner's file.
two_held, one_held, one_phospho_held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nrxn2_nlgn1_contact_dlg4", "nrxn1_beta_nlgn1_dlg4", "nrxn1_beta_phospho_nlgn1_dlg4",
))
parts: tuple[Component, ...] = (
    NeuroliginRetention(contact=occupied, scaffold=dlg4,
                        retained=two_held).named("l01_nrxn2_nlgn1_dlg4_retention"),
    NeuroliginRetention(contact=contact, scaffold=dlg4,
                        retained=one_held).named("l01_nrxn1_nlgn1_dlg4_retention"),
    NeuroliginRetention(contact=phospho_contact, scaffold=dlg4,
                        retained=one_phospho_held).named("l01_nrxn1_phospho_nlgn1_dlg4_retention"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
