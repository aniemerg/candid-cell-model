"""R-HSA-4086223. Resolve alpha11beta1 against three alternatives.

PMID 15383545 Fig 5 and Oulu thesis ISBN 978-951-42-8654-4 report
apparent human I-domain Kd on collagen IX of 30, 55, 294 and 53 nM
for alpha1, alpha2, alpha10 and alpha11. Use their ratios only.
One COL3-domain contact was seen for alpha1 and alpha2. Assume
mutually exclusive presentation for the same patch and permissive
divalent ions. I-domain affinity does not establish whole-cell avidity.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col9_nc4 import intact, retained
from runs.contributions.l02_col16a1 import engaged as alpha1
from runs.contributions.l02_col22a1 import engaged as alpha2
from runs.contributions.l02_itga10 import engaged as alpha10
from runs.contributions.l02_itga11 import engaged as alpha11
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeIXAccessibility(Component):
    source = (
        "Permit four receptor demands and one protease encounter at "
        "unit input. Assume temporary exclusion of MMP13 while held. "
        "The shorter NC4 removal in l02_col9_nc4 leaves COL3 available."
    )
    matrix: Stock = reads_amount(U)
    limit = parameter(5 / T, nonnegative=True)
    access = share(matrix, capacity=limit * matrix, grant=proportional)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
alpha10_contacts: dict[str, Stock] = {}
for stage, matrix in (("intact", intact), ("trimmed", retained)):
    parts += (TypeIXAccessibility(matrix=matrix).named("ix_access_" + stage),)
    for alpha, engaged, kd in (
        (1, alpha1, 30), (2, alpha2, 55), (10, alpha10, 294), (11, alpha11, 53),
    ):
        # Equal association. Set alpha11 reference lifetime to the
        # illustrative 2 T used for type I contact.
        name = f"ix_{stage}_alpha{alpha}_beta1_talin"
        contact = cell.stock(cytosol, name, U)
        start[contact] = 0 * U
        if alpha == 10:
            alpha10_contacts[stage] = contact
        parts += (MatrixContact(receptor=engaged, matrix=matrix, bound=contact,
                                release=(0.5 * kd / 53) / T).named(name + "_binding"),)
# At equal IX and alpha11 supply vary alpha1. Compare type I adhesion
# and free IX accessible to MMP13. Count one talin and one IX trimer
# per bound state. Only intact states still include the NC4 domain.
