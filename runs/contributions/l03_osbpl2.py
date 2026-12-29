"""Q9H1P3 678115 and 678119 (binding, IDA), 678122 (transfer, IMP).
Wang et al., https://www.sciencedirect.com/science/article/pii/S1097276518309845
found ORP2-dependent plasma membrane cholesterol and PI(4,5)P2 changes
and in vitro transfer of both lipids. Select this phosphorylated lipid.
Assume rapid equilibration of accessible internal sterol with the ER
pool made by SC5D/DHCR7. No unique donor membrane assignment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l05_bdkrb2 import pip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ORP2Exchange(Component):
    source = (
        "Q9H1P3. Approximate a tightly coupled one-for-one cycle in the "
        "initial delivery direction. Ignore back-transfer and remodeling. "
        "Borrow illustrative 0.5 U/T at unit pools from citrate exchange. "
        "Surface PIP2 remains available to SYNJ2 and GIRK2 until moved."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * U * T), nonnegative=True)
    swap = cycle(rate=turnover * active * donor * lipid,
                 per_cycle=[move(1, donor, delivered), move(1, lipid, returned)], publish_extent=True)


active = cell.stock(cytosol, "active_orp2", U)
surface = cell.stock(cytosol, "surface_cholesterol", U)
internal = cell.stock(cytosol, "orp2_internal_pi45p2", U)
exchange = ORP2Exchange(active=active, donor=cholesterol, delivered=surface, lipid=pip2, returned=internal)
supply = synthesis(active, 0.05 * U / T, source="Assume steady recruitment to exchange sites.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative 20 T GPAT3 lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Track only transfers since pulse start at unit transfer capacity.
start: dict[Stock, Quantity] = {active: 1 * U, surface: 0 * U, internal: 0 * U}
