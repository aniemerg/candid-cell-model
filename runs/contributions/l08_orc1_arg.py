"""Human-GEM 2.2.0 MAR06307 and MAR06308, choose SLC25A15 Q9Y619.
PMID 12807890 human ORC1 homoexchange Km 0.22 mM ornithine,
1.58 mM arginine and 2.52 mM citrulline. Borrow as half-occupancy
proxies for heteroexchange at 1 mM/U. Like ORC2, exchange basic
monocations without the extra GEM proton. Citrulline exchange in
l03_orc1 separately includes a buffered proton with neutral substrate.

Compare RARS2 charging and OTC replenishment at fixed matrix arginine
with varied cytosolic ornithine. One matrix arginine supplies cytosolic
ARG1 per ornithine entering. Existing ORC1 turnover retains its local
10 min/T convention. Niu PMID 35579278 EV2 Tab3 row 10445 hepatic
total 1.8 million copies does not resolve ploidy or inserted sites/U.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_orc1 import active, inside, matrix_orn, ornithine
from runs.contributions.l03_rars2 import arginine as arg_m
from runs.contributions.l06_arg1 import arginine as arg_c
from runs.contributions.l09_turnover import Access


class OrcOneArg(Component):
    source = (
        "Reserve citrulline occupancy first as in l03_orc1, then let "
        "remaining sites compete symmetrically in both directions. "
        "Assume matched 1/T turnover and 2/T shared matrix Arg access."
    )
    carrier: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    oc: Stock = reads_amount(U)
    om: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    am: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ko = parameter(0.22 * U, within=(0.001, 1000))
    ka = parameter(1.58 * U, within=(0.001, 1000))
    _available = carrier * (2.52 * U) / (2.52 * U + cit)
    _rate = turnover * _available / (1 + oc / ko + ac / ka) / (1 + om / ko + am / ka)
    # Opposing fluxes cancel at equal Arg:Orn ratios under equal volumes.
    inward_arg = cycle(rate=_rate * om / ko * ac / ka,
                       per_cycle=[move(1, om, oc), move(1, ac, am)], publish_extent=True)
    exchange = cycle(rate=_rate * oc / ko * am / ka,
                     per_cycle=[move(1, oc, om), move(1, am, ac)], publish_extent=True)


route = OrcOneArg(carrier=active, cit=inside, oc=ornithine, om=matrix_orn, ac=arg_c, am=arg_m)
parts: tuple[Component, ...] = (route, Access(pool=arg_m).named("matrix_arginine_access"))
start: dict[Stock, Quantity] = {}
