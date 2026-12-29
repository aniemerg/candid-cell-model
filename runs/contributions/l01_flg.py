"""R-HSA-8942224, PMID 7543090. Filaggrin at a keratin-linked plaque.

Choose the DSC2 alternative. In a differentiating epidermal pulse
interpret the shared keratin contacts as KRT1-containing tonofilament
footprints. Supply mature filaggrin after profilaggrin processing.
One available FLG equivalent binds the filament portion per plaque.
No direct FLG:DSC2 contact or irreversible envelope formation assumed.

At matched plaque inputs compare POF1B partition and keratin return
with varying FLG. Assume the local footprint is unavailable for POF1B
or detachment until FLG release. Count decorated once in mature FLG,
DSC2 and keratin contact totals. l01_pof1b shares the available links.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_dsc2 import attached
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TonofilamentContact(TransContact):
    source = (
        "Borrow DSC2 keratin encounter 1/(U T) and loss 0.4/T "
        "for reversible association before cross-linking. Absolute "
        "epidermal concentrations and dwell times are unknown."
    )


free = cell.stock(cytosol, "mature_filaggrin", U)
decorated = cell.stock(cytosol, "filaggrin_dsc2_tonofilament", U)
parts: tuple[Component, ...] = (
    TonofilamentContact(receptor=free, sites=attached, occupied=decorated, dissociation=0.4 / T),
)
start: dict[Stock, Quantity] = {free: 0 * U, decorated: 0 * U}
