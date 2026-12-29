"""Q8TE23, PMID 11917125 human sweet receptor response.
Use TAS1R2/TAS1R3 and one effective sucrose site. In a conditional
coexpression scenario compare glutamate-bound umami receptor as
TAS1R2 varies at fixed TAS1R3. Track both chains from free ER to
paired, COPII, Golgi, free surface and occupied states. Do not
infer coexpression in all taste cells or gustducin output.

Use a finite external aliquot as in l10_si. In a separate shared
luminal comparison, bound sucrose withholds two hexose units from
sucrase until release. No transport through the receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_tas1r3 import UmamiSites, third, coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_si import sucrose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SweetSites(UmamiSites):
    source = (
        "Assume the umami branch stable ER pairing and 1 T "
        "surface ligand residence. Use 100 mM effective midpoint "
        "within the high-millimolar sugar assay regime at 1 mM/U "
        "as in SI. This is an assumption, not a measured Kd."
    )


second = cell.stock(cytosol, "er_tas1r2", U)
er, loaded, outbound, golgi, site, occupied = states = tuple(
    cell.stock(cytosol, "sweet_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "surface", "sucrose_bound")
)
parts: tuple[Component, ...] = (
    SweetSites(first=second, third=third, complex_pool=er, site=site, ligand=sucrose,
               occupied=occupied, association=0.01 / (U * T)),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("sweet_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=site).named("sweet_delivery"),
    Access(pool=third).named("er_tas1r3_access"),
    Access(pool=sucrose).named("outside_sucrose_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (second, *states)}
