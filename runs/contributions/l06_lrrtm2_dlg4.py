"""O43300 LRRTM2. Engaged LRRTM2 retains PSD-95, so LRRTM2 sites cap a three-part synaptic complex.

PMID 20064388 (de Wit et al. 2009, Neuron; hippocampal neurons, shRNA
and in vivo lentiviral knockdown): LRRTM2 binds neurexin 1 alpha and
beta, interacts with PSD-95, and regulates surface expression of AMPA
receptors. Knockdown lowers excitatory but not inhibitory synapses.
PMID 20064387 (Ko et al. 2009, Neuron): LRRTM2 binds only neurexins
lacking the splice site 4 insert.

l01_nrxn1 already pairs the insert-free NRXN1-beta cohort with a
finite supply of LRRTM2 sites. This adds the intracellular side. One
PSD-95 (the free DLG4 of l12_scribble) is retained on one engaged
neurexin-LRRTM2 contact, on either neurexin tail state. The finite
LRRTM2 supply therefore limits the neurexin-LRRTM2-PSD-95 complex:
no LRRTM2 sites, no contact, no retained PSD-95.

Shared partner: PSD-95 held here is not free for NR2B retention
(l08_dlg4), NGL-1, ABR, MPP2 or palmitoylation. Neurexin: a contact
carrying PSD-95 must lose it before the contact can part, so retained
contacts last longer and less NRXN1-beta returns for NLGN1 and CASK.
Requiring trans engagement for stable retention and the ordered
release are assumptions shared with l12_lrrc4c. They are not shown
for LRRTM2.

As elsewhere in this cell, both faces of the synapse sit in one
compartment: neurexin from the presynaptic cohort, LRRTM2 and PSD-95
from the postsynaptic face. The AMPA receptor effect is not modeled.
The only AMPA cohort here is a GluA4 homomer with no PSD-95 link.

Off without LRRTM2 sites, which start at zero. Compare PSD-95-retained
NR2B and NLGN1 contacts across LRRTM2 sites at matched NRXN1 and
DLG4. Each retained state counts one neurexin, one LRRTM2 site and one
DLG4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nrxn1 import contact, phospho
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ContactRetention(Component):
    source = (
        "PMID 20064388, LRRTM2 interaction with PSD-95. No affinity "
        "measured. Borrow the 1/(U T) association and 4 T residence "
        "that l08_dlg4 and l12_lrrc4c use for PSD-95 on a PDZ ligand. "
        "One PSD-95 per contact. Neurexin tail phosphate is carried "
        "unchanged."
    )
    contact: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=encounter * contact * scaffold,
                    per_cycle=[move(1, contact, retained), spend(1, scaffold)], publish_extent=True)
    release = cycle(rate=off * retained, per_cycle=[move(1, retained, contact), form(1, scaffold)])


plain_held, phospho_held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nrxn1_beta_lrrtm2_trans_dlg4", "nrxn1_beta_phospho_lrrtm2_trans_dlg4",
))
parts: tuple[Component, ...] = (
    ContactRetention(contact=contact, scaffold=dlg4, retained=plain_held).named("l06_lrrtm2_dlg4_retention"),
    ContactRetention(contact=phospho, scaffold=dlg4,
                     retained=phospho_held).named("l06_phospho_lrrtm2_dlg4_retention"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
