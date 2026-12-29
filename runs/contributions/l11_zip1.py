"""Optional ZIP1 surface pulse feeding ZnT5/6 and lysosomal storage.

Compare ZIP4 retrieval and Golgi metalation at fixed external zinc,
Golgi protons and apo-TNAP. ZIP1 moves one zinc per event without
retaining it. The extracellular loss equals both uptake extents.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_zip4 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZipOne(Component):
    source = (
        "Q9NY26 RHEA:29351. PMID 11301334 human K562 zinc uptake and "
        "plasma membrane localization. Select inward transport through "
        "the surface population. Assume 10 micromolar per U bath, so "
        "apparent Km 3.5 micromolar becomes 0.35 U. Borrow ZIP4 maximum "
        "0.5/T at permissive gradients and assume joint demand capped at "
        "twice the reference ZIP4 uptake hazard. No ER transport."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bath, capacity=ceiling * bath, grant=proportional)
    enter = flow(source=bath, target=mobile,
                 rate=turnover * carrier * bath / (bath + 0.35 * U), publish_total=True)


carrier = cell.stock(cytosol, "surface_zip1", U)
route = ZipOne(carrier=carrier, bath=outside, mobile=mobile)
supply = synthesis(carrier, 0 * U / T, source="Optional ZIP1 surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow ZIP4 10 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
