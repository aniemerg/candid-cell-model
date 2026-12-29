"""R-HSA-216058, PMIDs 16413178 and 11054877. Select alpha7X2
in a muscle pulse with existing nidogen-retained matrix. Use 511
and 521 per recombinant panel in resolving the 512 event label.
Apply the reported preference for 211/221 over alpha5 trimers
qualitatively. Leave 411 outside this pulse. Keep 111 binding
in l05_ln111_partners. Exclude 332 from the alpha7 branch.

Use only unmodified receptors during the ART1-free comparison.
PMC1134699 suggests site-dependent effects of modification and
the shared marked cohort lacks site resolution. At fixed receptor
supply compare occupied 111 and BCAM access with additional 211.
Count one alpha7beta1, one intact laminin trimer and one nidogen
per contact. Use no additional talin or calcium debit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_alpha6_laminin import ln211, ln221, ln511, ln521
from runs.contributions.l11_art1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaSevenContact(MatrixContact):
    source = "Borrow laminin-111 2 T residence. Assume unit capture for preferred trimers and half for others."


labels = ("211", "221", "511", "521")
states = tuple(cell.stock(cytosol, "alpha7beta1_nidogen_ln" + name, U) for name in labels)
parts: tuple[Component, ...] = tuple(
    AlphaSevenContact(receptor=receptor, matrix=pool, bound=held, association=scale / (U * T))
    .named("alpha7_ln" + name)
    for name, pool, held, scale in zip(labels, (ln211, ln221, ln511, ln521), states, (1, 1, 0.5, 0.5))
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
