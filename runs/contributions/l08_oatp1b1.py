"""Human-GEM MAR11798. Follow the inward equation despite the
outward title. PMID 26383540 human OATP1B1 apparent Km 0.22 µM
for coproporphyrin III, distinct from isomer I or reduced CPOX
substrate. Use 1 µM/U for accessible extracellular pigment.

PMID 19129463 reports bicarbonate efflux with OATP uptake in CHO
cells. Treat one bicarbonate per pigment as a reconstruction
assumption, not a measured coupling ratio for this substrate.
At fixed bath pigment compare CAD substrate as transporter varies.
Count both pigment pools across ABCB6 export and uptake, and one
opposing bicarbonate per entry. Shared exterior represents sinusoidal
space in this conditional comparison. No claim of red-cell uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_abcb6 import inside, exported
from runs.contributions.l12_slc26a3 import bicarbonate, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PigmentCapture(Component):
    source = (
        "Assume independent saturation, 1 U bicarbonate midpoint, "
        "1/T maximum as in OATP1A2, fixed pH and negligible competing "
        "anions over a short inward pulse. Countercharge buffered."
    )
    sites: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    half = parameter(0.22 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=turnover * sites * external / (half + external) * bi / (1 * U + bi),
        per_cycle=[move(1, external, internal), move(1, bi, bo)], publish_extent=True,
    )


surface = cell.stock(cytosol, "sinusoidal_slco1b1", U)
route = PigmentCapture(sites=surface, external=exported, internal=inside, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(surface, 0 * U / T, source="Optional hepatic surface pulse."),
    degradation(surface, 0.1 / T, source="Borrow OATP1A2 effective surface residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
