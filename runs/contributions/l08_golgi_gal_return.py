"""Human-GEM MAR00918. Select SLC35A2 (PMID 12682060,
9010752) for the UDP-galactose/UMP pair rather than assigning
a second carrier. Retain l03_gale forward transfer. Extend to
reverse flux under the reconstruction's reversibility assumption.

At fixed initial Golgi donor compare lactose production and
cytosolic GALE recovery as UMP increases. Every returned donor
removes one cytosolic UMP available to NT5C3A and restores one
Golgi counter-substrate. Count donor and UMP on both sides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_gale import carrier, galactose, gal, counter, ump
from runs.contributions.l09_turnover import Access


class GalactoseReturn(Component):
    source = (
        "Assume equal effective volumes and symmetric low-occupancy "
        "kinetics. Match l03_gale exchange 1/(U² T). Net requests "
        "balance at equal UDP-Gal to UMP ratios."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    reverse = cycle(rate=exchange * active * lumen * free,
                    per_cycle=[move(1, lumen, cyt), move(1, free, returned)], publish_extent=True)


route = GalactoseReturn(active=carrier, cyt=galactose, lumen=gal, free=ump, returned=counter)
parts: tuple[Component, ...] = (route, Access(pool=ump).named("cytosolic_ump_access"))
start: dict[Stock, Quantity] = {}
