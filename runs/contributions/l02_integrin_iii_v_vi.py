"""R-HSA-2327695. Compare fibrillar and beaded collagen contacts.

PMID 10713152 supports both beta1 partners in adhesion to III and V.
PMID 11572855 finds weaker human alpha2I recognition of VI than
fibrillar collagens, with alpha1I favoring basement membrane and
beaded collagens. Retain direction only. Use existing processed
III, N-processed V with C processing implicit, and secreted VI
tetramers. One available patch per matrix unit in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l02_col6 import secreted
from runs.contributions.l02_col16a1 import engaged as alpha1
from runs.contributions.l02_col22a1 import engaged as alpha2
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# Borrow l02_integrin_iv twofold encounter contrast on selected
# substrates, with 2 T residence independent of receptor identity.
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, matrix, first, second in (
    ("iii", third, 0.5, 1),
    ("v", cut, 1, 1),
    ("vi", secreted, 1, 0.5),
):
    for alpha, receptor, exposure in ((1, alpha1, first), (2, alpha2, second)):
        name = f"itga{alpha}_itgb1_talin_collagen_{label}"
        contact = cell.stock(cytosol, name, U)
        start[contact] = 0 * U
        parts += (MatrixContact(receptor=receptor, matrix=matrix, bound=contact,
                                association=exposure / (U * T)).named(name + "_capture"),)
# At equal receptor input exchange III and VI site pulses. Compare
# collagenase access, XIV retention and V occupancy. Each contact
# holds one talin and receptor, and three chains for III/V versus
# twelve for VI. Hepatocyte bulk abundance cannot set matrix levels.
