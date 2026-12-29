"""R-HSA-4084912, PMID 18775695. Select reversible recognition
of the exposed alpha1(IV) NC1 fragment in an endothelial comparison.
Use a finite extracellular fragment pulse. The existing MMP2
fragment sets do not establish an intact isolated NC1 yield. Assume
one accessible contact per talin-engaged alpha1beta1 with the
collagen II contact scales 1/(U T) and 0.5/T. Compare intact
collagen IV binding and PTPN2 recruitment at equal receptor input.
Retain one integrin and one talin per occupied fragment.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact, alpha1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NcOneContact(MatrixContact):
    source = __doc__


fragment = cell.stock(cytosol, "extracellular_col4a1_nc1", U)
held = cell.stock(cytosol, "arresten_alpha1_beta1_talin", U)
parts: tuple[Component, ...] = (
    NcOneContact(receptor=alpha1, matrix=fragment, bound=held),
)
start: dict[Stock, Quantity] = {fragment: 0 * U, held: 0 * U}
