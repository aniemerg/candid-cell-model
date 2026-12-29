"""Q9NP94 RHEA:29351. Human ZIP2 expression study (PMID 10681536)
measured saturable Zn uptake without a required Na or K gradient.
Map apparent Km 3 µM to 0.3 U at the ZIP1 bath scale of 10 µM/U.

Supply a surface cohort under permissive conditions. Each zinc gained
by the mobile pool depletes the extracellular input sensed by ZIP4.
Follow ZIP4 withdrawal and lysosomal uptake with ZIP1 and ZIP4 sharing
the finite bath. Include enzyme-bound and stored zinc in the balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_zip4 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceZipTwo(Component):
    source = (
        "Assume fixed pH, membrane potential and bicarbonate, negligible "
        "other metals and buffered internal free zinc for the uptake "
        "pulse. Borrow ZIP4 0.5/T maximum turnover without its retrieval."
    )
    surface: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    km = parameter(0.3 * U, within=(0.001, 1000))
    maximum = parameter(0.5 / T, nonnegative=True)
    uptake = flow(source=bath, target=mobile, rate=maximum * surface * bath / (km + bath),
                  publish_total=True)


surface = cell.stock(cytosol, "surface_zip2", U)
route = SurfaceZipTwo(surface=surface, bath=outside, mobile=mobile)
parts: tuple[Component, ...] = (
    route,
    synthesis(surface, 0 * U / T, source="No continued insertion during this optional pulse."),
    degradation(surface, 0.1 / T, source="Borrow ZIP4 10 T surface residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
