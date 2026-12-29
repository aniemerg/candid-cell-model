"""Neural ZIP12 supplies ZnT3 and competes with ZIP1/4 for bath zinc.

During a zinc pulse compare vesicle proton use and VGLUT1 loading.
Count external, mobile and vesicular zinc alongside other bound stores.
No counterion assigned to the surface uptake step.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_zip4 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NeuralZincEntry(Component):
    source = (
        "Q504Y0 RHEA:29351. PMC3683776 mouse ZIP12 cellular uptake, "
        "Q5FWH7 apparent Km 6.6 nM. Borrow for human at ZIP1 bath "
        "10 micromolar/U, giving 0.00066 U. Shared ZIP1 access can "
        "limit uptake at low zinc. Assume low zinc recruits ZIP12 from "
        "reserve with this same midpoint, opposed by basal retrieval. "
        "Use ZIP4 0.5/T turnover, assume 1/T maximal recruitment and "
        "0.5/T return with 2/T free access."
    )
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(reserve, capacity=limit * reserve, grant=proportional)
    half = parameter(0.00066 * U, within=(0.000001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    return_rate = parameter(0.5 / T, nonnegative=True)
    recruit = flow(source=reserve, target=surface, rate=delivery * reserve * half / (half + bath))
    retrieve = flow(source=surface, target=reserve, rate=return_rate * surface)
    uptake = flow(source=bath, target=cyt, rate=turnover * surface * bath / (half + bath), publish_total=True)


reserve = cell.stock(cytosol, "perinuclear_zip12", U)
surface = cell.stock(cytosol, "surface_zip12", U)
parts: tuple[Component, ...] = (
    NeuralZincEntry(reserve=reserve, surface=surface, bath=outside, cyt=mobile),
    synthesis(reserve, 0 * U / T, source="Optional neuronal pulse."),
    degradation(reserve, 0.1 / T, source="Borrow ZIP4 10 T lifetime while internal."),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, surface: 0 * U}
