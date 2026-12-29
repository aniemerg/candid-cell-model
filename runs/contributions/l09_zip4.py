"""Finite external zinc pulse with substrate-dependent ZIP4 withdrawal.

Q6P5W5 rows 489894–5 (IDA). PMID 32348750 human ZIP4 endocytosis
supports a shared transport and sensing site. Use the same fractional
occupancy for import and retrieval. Compare retrieval with a fixed
zero retrieval rate at matched bath input. Include bath zinc alongside
mobile, lysosomal, chaperone and METAP1 zinc. Surface plus internal
carrier changes only by its effective delivery and retirement.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincEntry(Component):
    source = (
        "Assume permissive membrane conditions and negligible zinc held "
        "in transit. Treat external zinc as a separately labeled boundary "
        "stock. Set half occupancy at the l08_zinc 0.25 U pulse scale. "
        "At that amount and unit carrier match ZnT 1/T uptake hazard. "
        "Assume retrieval over 2 T there and one-T recycling. No explicit "
        "energy or sorting machinery and no high-load destruction branch."
    )
    bath: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    half = parameter(0.25 * U)
    turnover = parameter(0.5 / T, nonnegative=True)
    retrieval = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    occupied = surface * bath / (half + bath)
    uptake = flow(source=bath, target=available, rate=turnover * occupied, publish_total=True)
    withdraw = flow(source=surface, target=internal, rate=retrieval * occupied)
    recycle = flow(source=internal, target=surface, rate=delivery * internal)


outside = cell.stock(cytosol, "external_zinc", U)
surface = cell.stock(cytosol, "surface_zip4", U)
internal = cell.stock(cytosol, "internalized_zip4", U)
route = ZincEntry(bath=outside, available=mobile, surface=surface, internal=internal)
supply = synthesis(surface, 0.1 * U / T, source="Assume balanced delivery at 1 U surface.")
loss = degradation(surface, 0.1 / T, source="Borrow ZnT 10 T lifetime, recycling pool protected.")
parts: tuple[Component, ...] = (route, supply, loss, Access(pool=surface).named("zip4_access"))
# No added bath cohort by default. All tracked ZIP4 starts surface accessible.
start: dict[Stock, Quantity] = {outside: 0 * U, surface: 1 * U, internal: 0 * U}
