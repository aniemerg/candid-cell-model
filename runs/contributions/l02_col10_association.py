"""R-HSA-8944262 Q03692. Cartilage COL10A1 homotrimer.
Select hydroxylated chains with one representative accessible site
per associated set as in l02_col10_glycan. Resolve association before
completion of the helix. No new hydroxylysine formed in this step.

Three chain U replace one U of direct site input. Follow competing
type IV COLGALT1 capture, COPII demand and eventual binding to II/XI.
Count three chains per enzyme-held intermediate or exported trimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col10_glycan import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXAssociationER(ProcollagenHomotrimer):
    source = "R-HSA-8944262. Borrow type III association scale 1 U/T at 3 U available chains."


chain = cell.stock(cytosol, "er_col10a1_chain", U)
route = TypeXAssociationER(chain=chain, trimer=site)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {chain: 0 * U}
