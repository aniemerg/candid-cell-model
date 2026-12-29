"""PMC2634944 developing rodent synapses support SAP102 trafficking
of both receptor classes. Transfer the Sec8 route (doi:10.1038/ncb990)
to an optional human neuronal GluN1/GluN2A post-Golgi cohort. Leave
the existing direct delivery path available for untethered receptors.
Assume one effective SAP102 contact per assembled tetramer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dlg3 import DendriticTether, scaffold, free
from runs.contributions.l03_grin1 import golgi, closed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Grin2aDelivery(DendriticTether):
    source = (
        "Match GluN2B 1/(U T) capture and recruitment, 4 T scaffold "
        "residence and 1 T delivery. Lump vesicle travel into capture."
    )


held = cell.stock(cytosol, "sap102_postgolgi_glun12a", U)
docked = cell.stock(cytosol, "sap102_exocyst_glun12a", U)
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("sap102_cargo_choice"),
    Access(pool=golgi).named("glun12a_surface_routes"),
    Access(pool=held).named("glun12a_tether_access"),
    Grin2aDelivery(scaffold=scaffold, cargo=golgi, held=held, exocyst=free,
                   docked=docked, exposed=closed),
)
# Compare GluN2B delivery and calcium entry across GluN2A inputs.
# One scaffold and two GluN2A per held or docked, one exocyst per docked.
start: dict[Stock, Quantity] = {held: 0 * U, docked: 0 * U}
