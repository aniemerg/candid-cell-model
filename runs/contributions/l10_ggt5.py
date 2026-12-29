"""MAR04176. Compare DPEP1 and ANPEP access to Cys-Gly after
MRP1 release in a bath with GGT5, with or without GGT1. Each
hydrolysis retains one glutamate, one cysteine and one glycine.
No direct uptake implied. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_ggt1 import gsh, pair, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfaceGgtFive(Component):
    source = (
        "P36269 PMC3099546 Figs 2D and 4B human GGT1 cleaves GSH about "
        "46 times faster per microgram than GGT5. Assume similar active "
        "mass per U and transfer this rate ratio to maximal activity, "
        "GGT1 at 1/T. Borrow 10.6 micromolar midpoint (100 micromolar/U) "
        "for comparison at low acceptor concentrations."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    dipeptide: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    turnover = parameter(1 / (46 * T), nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (0.106 * U + substrate),
                      per_cycle=[move(1, substrate, dipeptide), form(1, glutamate)],
                      publish_extent=True)


active = cell.stock(cytosol, "surface_active_ggt5", U)
route = SurfaceGgtFive(enzyme=active, substrate=gsh, dipeptide=pair, glutamate=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional mature surface GGT5 supply."),
    degradation(active, 0.1 / T, source="Borrow GGT1 mean surface residence 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
