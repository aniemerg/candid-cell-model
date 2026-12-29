"""Export DSCAML1 to homophilic neuronal contacts.

Q8TD84, PMID 11453658 and doi:10.1111/gtc.12831 support cell
surface delivery and homophilic recognition. Track export-ready
full-length receptor through finite COPII loading and Golgi transit.
Assume prior folding and glycosylation permissive. Supply opposing
surface equivalents as a boundary. Do not transfer DSCAM netrin
signaling or infer neurite geometry from contact occupancy.

Vary ER receptor input at matched opposite sites and compare
competing GluA2 export and contact assembly. Count a single cellular
chain at every stage and one additional opposing chain per contact.
Only the loaded export intermediate retains coat capacity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HomophilicContact(TransContact):
    source = "Assume one local partner per opposing site, 1/(U T) encounter and 2 T residence."


er, loaded, outbound, golgi, surface, opposed, held = states = tuple(
    cell.stock(cytosol, "dscaml1_" + label, U) for label in (
        "er_ready", "copii", "outbound", "golgi", "surface", "opposed", "trans_contact",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("dscaml1_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("dscaml1_surface"),
    HomophilicContact(receptor=surface, sites=opposed, occupied=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
