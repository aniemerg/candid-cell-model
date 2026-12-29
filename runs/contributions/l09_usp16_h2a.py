"""R-HSA-5690157, PMID 18172164. Use the existing active
mitotic USP16 cohort after envelope breakdown, assuming chromatin
exposure to the same enzyme that resets PLK1. Count one K119 site
and one USP16 while occupied. Compare PLK1 recycling and remaining
H2Aub at matched USP21 input. Mirror USP21's buffered writer boundary.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_klhl22 import dub
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub


class MitoticHistoneCapture(Usp21Capture):
    source = "Borrow nuclear USP21 1 T encounter at unit input and 0.5/T escape with one accessible mark."


class MitoticHistoneEditing(Usp21Hydrolysis):
    source = "Assume one hydrolysis per T at occupancy as for USP21. Return enzyme to mitotic pool."


held = cell.stock(nucleus, "usp16_h2ak119ub", U)
released = cell.stock(nucleus, "usp16_returned_histone_ub", U)
parts: tuple[Component, ...] = (
    Access(pool=dub).named("mitotic_usp16_access"),
    Access(pool=held).named("usp16_histone_access"),
    MitoticHistoneCapture(inhibitor=dub, partner=h2aub, bound=held),
    MitoticHistoneEditing(occupied=held, enzyme=dub, site=h2a, returned=released),
)
start: dict[Stock, Quantity] = {held: 0 * U, released: 0 * U}
