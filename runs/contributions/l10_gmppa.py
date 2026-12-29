"""Compare GMDS demand and GMPPB GTP use with product capture on
and off. Existing PMM2 feeds mannose 1-P to the active complex in
l12_mpi. Include inhibited units in enzyme totals, and their ligand
in the GDP-mannose balance. Bound sugar donor is unavailable to GMDS.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gmds import mannose
from runs.contributions.l12_mpi import activator
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MannoseProductFeedback(Component):
    source = (
        "Human-GEM MAR04387. Human complex DOI 10.1038/s41594-021-00591-9 "
        "shows GDP-Man sensing by noncatalytic GMPPA with inhibition of "
        "GMPPB. Represent one regulatory contact per effective catalytic "
        "unit within the preassembled complex. Assume full inhibition, "
        "1 U midpoint, 1 T dwell and protection during occupancy. "
        "Only free complex has turnover through l12_mpi."
    )
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * available * product,
        per_cycle=[move(1, available, inhibited), spend(1, product)], publish_extent=True,
    )
    release = cycle(
        rate=dissociation * inhibited,
        per_cycle=[move(1, inhibited, available), form(1, product)], publish_extent=True,
    )


held = cell.stock(cytosol, "gmppa_gmppb_bound_gdp_mannose", U)
route = MannoseProductFeedback(available=activator, product=mannose, inhibited=held)
parts: tuple[Component, ...] = (route, Access(pool=activator).named("gmppb_access"))
start: dict[Stock, Quantity] = {held: 0 * U}
