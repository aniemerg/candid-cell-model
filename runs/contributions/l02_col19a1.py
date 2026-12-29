"""R-HSA-8944233 Q14993. PMID 12788917 observed N-terminal
oligomers of different sizes in human umbilical cord. Follow only
the first pair of secreted homotrimers. Assume committed association
with redox conditions buffered. No conversion of the tissue fraction
to a production rate. Supply a conditional pulse only.

Vary chains at fixed type VI input and compare shared COPII occupancy.
Each loaded cargo holds one slot. Count three chains per trimer and
six per paired unit. The latter is a lower-order assembly endpoint.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXIXTrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944233. Borrow type III scale, 1 U/T assembly at 3 U chains."


class TypeXIXPair(Component):
    source = (
        "PMID 12788917. Borrow 2 T secretion and 0.25/(U T) effective "
        "pairing including symmetry from type IV. Distinct N-terminal interface."
    )
    cargo: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    association = parameter(0.25 / (U * T), nonnegative=True)
    secrete = flow(source=cargo, target=available, rate=transit * cargo)
    pair = cycle(rate=association * available * available,
                 per_cycle=[spend(2, available), form(1, paired)], publish_extent=True)


chain, folded, loaded, outbound, golgi, secreted, paired = states = tuple(
    cell.stock(cytosol, "col19a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "secreted", "paired")
)
parts: tuple[Component, ...] = (
    TypeXIXTrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xix_export"),
    TypeXIXPair(cargo=golgi, available=secreted, paired=paired),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
