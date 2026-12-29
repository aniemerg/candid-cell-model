"""PMID 12975355. Select the juxtaparanodal model with TAG-1
in cis with Caspr2 and homophilic recognition of apposed glial
TAG-1. Borrow this arrangement from myelinated fibers only. Use
the existing apposed CNTN2 contact pool as the glial boundary.
No direct conductance or channel stoichiometry assigned.

At fixed glial supply compare NCAM1 and tenascin-C occupancy as
axonal Caspr2 varies. Each cis or retained unit holds one axonal
CNTN2 and Caspr2. Only retained also holds one apposed CNTN2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cntn2 import free as glial
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalContact(TransContact):
    source = (
        "Assume 1/(U T) encounter, 2 T cis residence and 10 T "
        "apposed residence as for CNTN2:NCAM1. Require glial "
        "release before dispersal of the axonal pair."
    )


axonal, caspr, cis, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "axonal_cntn2", "mobile_axonal_cntnap2", "cntn2_caspr2", "juxtaparanodal_tag1_caspr2_tag1",
))
parts: tuple[Component, ...] = (
    AxonalContact(receptor=caspr, sites=axonal, occupied=cis).named("caspr2_cis"),
    AxonalContact(receptor=cis, sites=glial, occupied=retained, dissociation=0.1 / T).named("caspr2_trans"),
    Access(pool=cis).named("caspr2_cis_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
