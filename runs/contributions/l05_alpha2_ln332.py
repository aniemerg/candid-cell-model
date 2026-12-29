"""R-HSA-349626. PMID 9645947 implicates alpha2beta1 in
laminin-5 adhesion in human colonic cell lines. Transfer only
the contact to a conditional epithelial surface. Select intact
secreted LAMA3:LAMB3:LAMC2 before gamma2 processing. Treat
adhesion as effective binding with buffered divalent ions.

At matched collagen VII and laminin delivery vary talin-associated
alpha2beta1. Compare hemidesmosome recruitment and gamma2 cleavage.
Count one receptor, one talin and one laminin trimer per contact.
Exclude collagen VII from this direct branch. The ternary collagen
contact remains in l02_integrin_vii.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact, alpha2
from runs.contributions.l02_laminin332 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamininContact(MatrixContact):
    source = "Assume one exposed site per intact trimer. Borrow collagen 1 T unit encounter and 2 T residence."


bound = cell.stock(cytosol, "itga2_itgb1_talin_laminin332", U)
parts: tuple[Component, ...] = (LamininContact(receptor=alpha2, matrix=secreted, bound=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
