"""R-HSA-216072 PMC6450055 identifies VWF C4 recognition by
alphaIIb beta3. Supply accessible extracellular C4 equivalents
without inferring multimer abundance. Assume permissive cations,
the FN comparison's 1 T unit capture and 2 T residence, and no
force dependence. Count one talin, receptor and C4 site per
contact. Follow available fibronectin sites as C4 competes with
fibronectin for the engaged receptor."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_itga2b import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VwfContact(MatrixContact):
    source = __doc__


c4 = cell.stock(cytosol, "external_vwf_c4_sites", U)
held = cell.stock(cytosol, "vwf_itga2b_itgb3_talin", U)
parts: tuple[Component, ...] = (
    VwfContact(receptor=engaged, matrix=c4, bound=held),
)
start: dict[Stock, Quantity] = {c4: 0 * U, held: 0 * U}
