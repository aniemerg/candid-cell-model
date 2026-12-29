"""R-HSA-4084903. Permit alpha10beta1 capture before talin on VI and IX.

PMIDs 11572855 and 15383545. Select canonical type VI tetramers
and both existing IX contexts, retaining the type IX relative
I-domain dissociation scale. Assume the same twofold stabilization
by talin used for II and IV. The type VI rate is a neutral comparator,
not an affinity relative to IX. No alpha5/6 supply inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col6 import secreted
from runs.contributions.l02_col9_nc4 import intact, retained
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_integrin_iv import BasementContactAllocation
from runs.contributions.l02_integrin_ix import alpha10_contacts
from runs.contributions.l02_itga10 import receptor, engaged
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


vi = cell.stock(cytosol, "itga10_itgb1_talin_collagen_vi", U)
parts: tuple[Component, ...] = (
    MatrixContact(receptor=engaged, matrix=secreted, bound=vi).named("alpha10_vi_adhesion"),
)
start: dict[Stock, Quantity] = {vi: 0 * U}
for label, matrix, adhesion, relative in (
    ("vi", secreted, vi, 1),
    ("ix", intact, alpha10_contacts["intact"], 294 / 53),
    ("ix_trimmed", retained, alpha10_contacts["trimmed"], 294 / 53),
):
    contact = cell.stock(cytosol, "itga10_itgb1_contact_" + label, U)
    start[contact] = 0 * U
    # Increase the 3/T access allowance for IX so the faster release
    # reference plus one unit talin encounter fits before allocation.
    parts += (
        BasementContactAllocation(state=contact, limit=(relative + 2) / T).named("contact_access_" + label),
        BasementContactAllocation(state=adhesion, limit=(relative + 2) / T).named("adhesion_access_" + label),
        MatrixContact(receptor=receptor, matrix=matrix, bound=contact,
                      release=relative / T).named("alpha10_contact_" + label),
        TalinAttachment(tracks=filament, tail=contact, talin=talin,
                        attached=adhesion).named("alpha10_talin_" + label),
    )
# Vary VI with matched IX and limiting talin. Compare MMP13 NC4 loss
# and receptor partition. Each pre-talin contact counts one receptor
# and one VI tetramer or IX trimer. Only intact IX includes NC4.
