"""An optional dietary pulse delivers intact carnosine to CARNMT1.

Distinguish apical lumen from serum CNDP1 substrate. With fixed acid
supply, compare tripeptide digestion and anserine production. The sum
of both PEPT1 extents equals the increase in buffered proton units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_carns1 import carnosine
from runs.contributions.l11_pept1 import active, acid, buffered, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DietaryCarnosine(Component):
    source = (
        "Human-GEM 2.2 MAR06871 one H+ per intact dipeptide. PMID 15630234 "
        "human Caco-2 uptake inhibited by competing peptides. Assume equal "
        "1 U occupancy scales for both cargos and 1/T turnover at unit acid. "
        "Tripeptide retains its existing low-load law, so immediate carrier "
        "competition here is one-sided. Both draw on finite luminal acid."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    entry = cycle(
        rate=activity * carrier * proton * cargo / (half + cargo + competitor),
        per_cycle=[move(1, cargo, product), move(1, proton, bound)], publish_extent=True,
    )


diet = cell.stock(cytosol, "luminal_carnosine", U)
parts: tuple[Component, ...] = (
    DietaryCarnosine(carrier=active, cargo=diet, competitor=outside, product=carnosine,
                     proton=acid, bound=buffered),
    Access(pool=acid).named("pept1_proton_access"),
)
start: dict[Stock, Quantity] = {diet: 0 * U}
