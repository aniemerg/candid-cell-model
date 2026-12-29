"""CPX-26795, 1:1 RPGRIP1L:RPGR. PMID 24981858 supports
modulation of PDE6D binding by the related RPGRIP1. Transfer the
limiting case of mutually exclusive contacts to the transition
zone. Compare ARL3-dependent INPP5E unloading and SPATA7 scaffold
occupancy with matched RPGR and different local RPGRIP1L amounts.
Count one RPGR in either scaffold and in each carrier dock.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_rpgrip1 import RpgrAnchor, free
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell


class TransitionZoneAnchor(RpgrAnchor):
    source = (
        "Borrow RPGRIP1 1/(U T) capture and 2 T residence without "
        "assuming a measured paralog affinity. Treat RPGRIP1L as "
        "prelocalized and stable during the carrier pulse."
    )


site = cell.stock(cilium, "transition_zone_rpgrip1l", U)
bound = cell.stock(cilium, "cpx26795_rpgrip1l_rpgr", U)
parts: tuple[Component, ...] = (TransitionZoneAnchor(receptor=site, sites=free, occupied=bound),)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U}
