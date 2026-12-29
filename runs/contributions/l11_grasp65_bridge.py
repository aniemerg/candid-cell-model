"""Compare rim-accessible Golgi cargo at matched ERK2 and mobile PLK1.
Include the cis interior with the medial interior in the cargo balance.
Count two GRASP65 units per bridge and one ATP phosphate per pS189.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gravin import free
from runs.contributions.l08_gorasp2 import CisternalResidence, golgi
from runs.contributions.l11_grasp55_mark import MitoticScaffoldMark, pair, atp_c, adp_c
from runs.contributions.l11_proctsc_tether import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisBridge(CisternalResidence):
    source = (
        "R-HSA-2314566. PMC3370171 GRASP self-interaction, "
        "doi:10.1038/ncomms2669 human cell cargo transport. Assume "
        "GRASP65 already at cis membranes can form a trans contact "
        "outside the free p115 docking zone. Borrow GRASP55 pair, "
        "escape and retention rates. Treat cis and medial interiors "
        "as alternative destinations of unresolved Golgi cargo."
    )


class PoloMark(MitoticScaffoldMark):
    source = (
        "PMC3370171 structural and tethering data support loss of "
        "GRASP self-interaction on S189 phosphorylation. Assume "
        "PLK1 accesses free GRASP65 between contacts, with CDK1 "
        "phase dependence absorbing priming. Borrow GRASP55 unit "
        "transfer rate. No reversal during this mitotic pulse."
    )


bridge, interior, marked = (cell.stock(cytosol, name, U) for name in (
    "gorasp1_bridges", "cis_interior_surface_cargo", "mitotic_gorasp1_ps189",
))
parts: tuple[Component, ...] = (
    CisBridge(mobile=client, bridges=bridge, accessible=golgi, interior=interior),
    PoloMark(kinase=free, phase=pair, plain=client, marked=marked, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bridge, interior, marked)}
