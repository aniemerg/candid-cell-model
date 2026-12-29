"""GIT2-short can shorten an ARF1 pulse and prolong Golgi cargo residence.

Preload a cohort of occupied KDEL receptors and set route.recognition
to 0.5/(U*U*T) as for other eligible l11_copi cargo. Compare 1 U supplied
GIT2-short with none. The default omits both pulses. Sum Golgi, coated,
inbound and returned for the receptor cohort. The endpoint counts ER
arrivals, before another round of receptor export.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l11_arf1 as arf, l11_copi as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GitHydrolysis(Component):
    source = (
        "R03 Q14161 rows 417367/417388 (IEA). PMC30970, ARF1 GAP assay "
        "and HeLa beta-COP redistribution support GIT2-short acting on "
        "ARF1. Assume access to the same activated membrane pool as "
        "C9orf72, matching its synthetic rate. Bound GDP is retained. "
        "Assume shared throughput equals two unit-GAP demands."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    reset = flow(
        source=active, target=inactive, rate=activity * enzyme * active, publish_total=True,
    )


# PMID 30846601, chicken KDEL receptor structures. Assume occupied Golgi
# receptor stays cargo-bound through COPI transfer and releases in the ER.
# Golgi/ER pH buffered. No direct interaction with GIT2 is implied.
enzyme = cell.stock(cytosol, "golgi_accessible_git2_short", U)
occupied = cell.stock(cytosol, "golgi_kdel_receptor_occupied", U)
coated = cell.stock(cytosol, "copi_kdel_receptor", U)
inbound = cell.stock(cytosol, "er_bound_kdel_receptor", U)
returned = cell.stock(cytosol, "returned_kdel_receptor", U)
switch = GitHydrolysis(enzyme=enzyme, active=arf.active, inactive=arf.inactive)
route = coat.CopiRetrieval(
    arf=arf.active, donor=occupied, free=coat.free, coated=coated,
    inbound=inbound, destination=returned,
).named("kdel_retrieval")
supply = synthesis(enzyme, 0 * U / T, source="No additional GIT2-short in the pulse.")
loss = degradation(enzyme, 0.1 / T, source="Assume same 10 T lifetime as the alternate GAP.")
parts: tuple[Component, ...] = (switch, route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, occupied, coated, inbound, returned)}
