"""R-HSA-2681694. Count one available extracellular TNC patch
per effective contact with mature surface syndecan-3. This counts
neither whole tenascin oligomers nor individual HS chains. Assume
one accessible footprint precludes concurrent integrin or FN1 use,
leaving other patches on the same oligomer available. Use the
tenascin 1/(U T) association and 2 T residence for a closed pulse.
Compare talin retention and FN1 masking as SDC3 sites increase.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_tenascin import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanThreeContact(MatrixContact):
    source = __doc__


surface = cell.stock(cytosol, "surface_hs_sdc3", U)
bound = cell.stock(cytosol, "sdc3_tenascin_c_contact", U)
parts: tuple[Component, ...] = (
    SyndecanThreeContact(receptor=surface, matrix=site, bound=bound),
    # Tenascin-C here and pleiotrophin in l02_sdc3_ptn both draw on surface SDC3.
    Access(pool=surface).named("surface_hs_sdc3_access"),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U}
