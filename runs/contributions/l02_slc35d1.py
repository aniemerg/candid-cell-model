"""ER boundary bookkeeping as in l02_uggt2.

Q9NTN3 713473 (TAS), 713480-1 (IEA), NCBI Gene 23169. Follow the
UDP-glucuronate branch of human SLC35D1, leaving UDP-GalNAc demand
unresolved. Count luminal donor availability, not transfer. Existing
l08_thyroxine assumes immediate access for a separate UGT1A3 route.
Withhold its substrate when isolating this transport pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_uggt2 import ump_er
from runs.contributions.l02_dolichol import ump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UroneTransport(Component):
    source = (
        "Assume 1:1 UMP countertransport and a net inward pulse. Match "
        "l02_uggt2 uptake at unit carrier and donor, 1/T per luminal "
        "UMP, sharing up to two such requests before proportional scaling."
    )
    active: Stock = reads_amount(U)
    source_sugar: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    limit = parameter(2 * U / T, nonnegative=True)
    access = share(counter, capacity=limit, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    supply = cycle(rate=activity * active * source_sugar * counter,
                   per_cycle=[move(1, source_sugar, lumen), move(1, counter, returned)],
                   publish_extent=True)


active = cell.stock(cytosol, "er_slc35d1", U)
lumen = cell.stock(cytosol, "er_luminal_udp_glucuronate", U)
route = UroneTransport(active=active, source_sugar=uronate, lumen=lumen, counter=ump_er, returned=ump)
supply = synthesis(active, 0 * U / T, source="Optional active transporter pulse only.")
loss = degradation(active, 0.2 / T, source="Borrow 5 T lifetime from ER quality control cohort.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 0 * U}
