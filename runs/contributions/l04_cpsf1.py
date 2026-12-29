"""Q10570, PMID 29274231. Human core structure supports one
CPSF160 scaffold with WDR33. Use the existing assembled scaffold as
product and reserve only soluble subunits during this short pulse.
Compare 0 and 1 U additional CPSF160 at fixed free WDR33 and CPSF30
for complete CPSF and FOS cleavage. Each downstream recognition
complex counts once toward each scaffold subunit. Include the initial
assembled pools when balancing supplemental subunits.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_cpsf4 as core
from runs.nuclear_inventory import cell, nucleus


class ScaffoldPair(core.CPSFAssembly):
    source = "Borrow recognition assembly 1/(U T) capture and 10 T residence, with no order inferred."


cpsf1 = cell.stock(nucleus, "available_cpsf160", U)
wdr33 = cell.stock(nucleus, "available_wdr33", U)
parts: tuple[Component, ...] = (
    core.Access(pool=core.scaffold).named("cpsf160_wdr33_access"),
    ScaffoldPair(cleavage=cpsf1, recognition=wdr33, assembled=core.scaffold, release=0.1 / T),
)
start: dict[Stock, Quantity] = {cpsf1: 0 * U, wdr33: 0 * U}
