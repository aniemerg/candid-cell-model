"""R-HSA-216064. PMID 7541634 reports adhesion in chick neurons
and alpha8-expressing cells. PMID 9548928 finds fragment-dependent
recognition with a soluble murine receptor. Choose an optional
extracellular fragment pulse for human alpha8beta1, keeping native
matrix TNC outside this comparison. Assume one exposed contact and
permissive ions. Use the nephronectin 1 T encounter at unit input
and 2 T residence. Compare nephronectin retention and ICAP1 access.
Count one fragment, receptor and talin per occupied site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l11_itga8 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FragmentRecognition(MatrixContact):
    source = __doc__


fragment = cell.stock(cytosol, "exposed_tnc_fragment", U)
held = cell.stock(cytosol, "tnc_fragment_itga8_itgb1_talin", U)
parts: tuple[Component, ...] = (
    FragmentRecognition(receptor=attached, matrix=fragment, bound=held).named("tnc_a8_fragmentrecognition"),
)
start: dict[Stock, Quantity] = {fragment: 0 * U, held: 0 * U}
