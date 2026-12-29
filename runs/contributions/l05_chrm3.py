"""P20309 Q9BVK8. PMID 21056967 reports ER retention and lower
surface M3 receptor with TMEM147. Assume reversible masking of an
export-competent cohort by one free ER TMEM147. Whether BOS assembly
also competes for that fraction is unknown. Leave assembled BOS intact.
Use l11_copii ER, transit, Golgi and surface conventions.

At fixed ER M3 vary free TMEM147 and compare surface arrival,
COPII capacity and new NOMO assembly. Sum six receptor states.
Each held receptor also retains one TMEM147. Track a short pulse
before ER disposal, further synthesis or surface internalization.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_copii as coat
from runs.contributions.l02_nomo3 import tmem
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class M3Retention(CapPartner):
    source = (
        "PMID 21056967 supports retention. Borrow 2/(U T) association "
        "and 0.5/T escape to resolve competition with 0.9/(U T) COPII "
        "capture during the same pulse. The cap port tracks ER M3."
    )


er, held, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "chrm3_" + name, U)
    for name in ("er", "er_tmem147", "loaded", "outbound", "golgi", "surface")
)
parts: tuple[Component, ...] = (
    M3Retention(cap=er, partner=tmem, occupied=held),
    Access(pool=er).named("chrm3_er_access"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("chrm3_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("chrm3_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, held, loaded, outbound, golgi, surface)}
