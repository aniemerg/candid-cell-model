"""Export an ER WNT1 pulse to the existing LRP6 ligand pool.

P04628, PMID 27492485 examines PORCN and WLS effects on WNT1
trafficking and secretion. Use the canonical lipidated subset,
transferring WNT3A stoichiometry to WNT1 as an approximation.
Assume local extracellular recapture. Secreted ligand does not
guarantee receptor priming.

At matched ER WNT1 vary WNT3A and compare WLS occupancy and WNT1
priming. Each modified chain retains one C16:1 group and releases
one CoA at transfer. From ready through Golgi each holds one WLS.
Include external, captured and cumulative priming in ligand totals.
Do not add direct extracellular input for this comparison.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_porcn as er
from runs.contributions.l06_wnt1 import outside
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntOneProcessing(er.WntProcessing):
    source = (
        "Borrow 1 T transfer and capture at unit inputs and 2 T "
        "release with WLS reuse. Assume low shared PORCN load."
    )


bare, modified, ready, loaded, outbound, arrived = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_wnt1", "er_palmitoleoyl_wnt1", "wls_wnt1", "copii_wls_wnt1",
        "outbound_wls_wnt1", "golgi_wls_wnt1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=er.escort).named("wls_client_access"),
    # Ligand release with WLS return and the exosome diversion of
    # l11b_wnt_exosome_ykt6 both draw on the Golgi WLS:WNT1 pool.
    Access(pool=arrived).named("golgi_wls_wnt1_access"),
    WntOneProcessing(enzyme=er.active, substrate=bare, donor=er.donor, free=er.coa,
                     modified=modified, escort=er.escort, ready=ready, arrived=arrived, outside=outside),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=arrived).named("wnt1_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
