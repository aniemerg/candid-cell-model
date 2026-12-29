"""Q6AI14 RHEA:29419. PMID 11447025 rabbit parietal cell
measurements support NHE4 recruitment to exchange under hyperosmotic
conditions. Borrow this context for a conditional active human cohort.
Hold osmotic state fixed. Do not infer a renal ammonium flux.

Vary active NHE4 in the same gastric ATP4A pulse. Basolateral sodium
entry removes a cytosolic proton that could otherwise reach the
canalicular lumen. Count sodium over two sides and proton equivalents
over three, including ATP4A hydrolysis contributions. No pH inference.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_nhe1 import SurfaceExchange, sodium_in, sodium_out, h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GastricExchange(SurfaceExchange):
    source = (
        "Borrow NHE1 reversible 1:1 occupancy with 3 U sodium "
        "and 1 U proton scales and assumed 0.9/T turnover. Active "
        "fraction is supplied for the chosen osmotic condition."
    )


active = cell.stock(cytosol, "basolateral_nhe4_active", U)
route = GastricExchange(carrier=active, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional gastric membrane supply."),
    degradation(active, 0.1 / T, source="Borrow NHE1 surface lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
