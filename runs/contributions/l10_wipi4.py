"""Q9Y484. At matched PI3P and WIPI4 vary available ATG2A.
Follow both PS exchange and ATG2B-supported PE delivery. Recruitment
uses one WIPI4 per occupied bridge. Total WIPI4 is free plus the two
bound states. PS redistributed to the patch also affects ATG2B.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_atg2b import wipi4
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wipi1 import Tether, active, pi3p, er_ps, patch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WipiFourTether(Tether):
    source = (
        "PMID 31271352 ATG2A transfers lipids between liposomes with "
        "WIPI4 recruitment at PI3P-bearing membranes. Borrow l09_atg2b "
        "0.5 U signal midpoint, 1/(U T) association and 2 T dwell. "
        "Use PS tracer and symmetric 0.5/(U T) transfer as for WIPI1. "
        "Assume alternative adaptors, negligible PI3P occupancy and "
        "protection of the engaged bridge."
    )


held = cell.stock(cytosol, "patch_atg2a_wipi4", U)
parts: tuple[Component, ...] = (
    WipiFourTether(bridge=active, adaptor=wipi4, signal=pi3p, bound=held, er=er_ps, patch=patch),
    Access(pool=wipi4).named("wipi4_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
