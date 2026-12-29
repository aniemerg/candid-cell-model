"""R-HSA-5173005. PMID 25544610 reports B3GLCT-dependent
secretion for a subset of tested TSR-bearing proteins. Select this
subset for the l02_pofut2 pulse with one sentinel TSR per protein.
Allow export before or after glucosylation. Assume an effective
twofold difference in export readiness, not measured coat affinity
or a requirement for glucose on every TSR protein.

Track the Glc-Fuc and Fuc-only cargo separately through Golgi
delivery. Count one fucose per cargo and one additional glucose
only in the Glc-Fuc route. At fixed UDP-glucose compare competing
UGGT2 use and COPII occupancy during a B3GLCT supply change.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_b3glct import acceptor, product
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TSRAccess(Component):
    source = "Allow 2/T shared access for extension and exit, using the standard coated cargo scale."
    glycoform: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(glycoform, capacity=limit * glycoform, grant=proportional)


parts: tuple[Component, ...] = (TSRAccess(glycoform=acceptor),)
start: dict[Stock, Quantity] = {}
for label, cargo, rate in (("fuc", acceptor, 0.45), ("glc_fuc", product, 0.9)):
    loaded, outbound, golgi, released = states = tuple(
        cell.stock(cytosol, "tsr_" + label + "_" + stage, U)
        for stage in ("copii", "outbound", "golgi", "secreted")
    )
    parts += (
        Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi,
                capture=rate / (U * T)).named("tsr_export_" + label),
        SurfaceDelivery(arrived=golgi, exposed=released).named("tsr_delivery_" + label),
    )
    start.update({s: 0 * U for s in states})
