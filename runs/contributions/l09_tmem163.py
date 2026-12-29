"""Q8TC26 RHEA:29351. PMID 31697912 reports outward Zn flux in
zinc-loaded human cell lines. Borrow dimeric form from rodent data
discussed there. Restrict to a surface cohort with favorable efflux
conditions and buffered counterions. No fixed proton coupling inferred.
Exported zinc can re-enter or trigger ZIP4 surface retrieval.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_zip4 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincExit(Component):
    source = (
        "Borrow ZIP4 0.25 U half-response and 0.5/T maximal turnover "
        "for matched initial hazards at equal amounts in either pool. "
        "Neither is a measured TMEM163 affinity or velocity."
    )
    carrier: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    export = flow(source=available, target=bath, publish_total=True,
                  rate=turnover * carrier * available / (half + available))


surface = cell.stock(cytosol, "surface_tmem163_dimer", U)
parts: tuple[Component, ...] = (
    ZincExit(carrier=surface, available=mobile, bath=outside),
    synthesis(surface, 0 * U / T, source="Optional pulse of surface dimers."),
    degradation(surface, 0.1 / T, source="Borrow ZIP4 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
