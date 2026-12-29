"""R-HSA-9856502. PMID 36658222 identifies cytosolic STARD7
in cellular Q distribution and a distinct mitochondrial role.
Treat the specific IMS handoff in Reactome as a hypothesis and
enable it only in a comparison. No assumption that outer membrane
delivery itself supplies the plasma membrane.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_stard7 import active
from runs.contributions.l10_respiration import ubiquinone
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class QTransfer(Component):
    source = (
        "One oxidized Q10 per occupied carrier. Compare absent "
        "transfer with 1/(U T) capture as for PC transport. "
        "Assume 1 T passage into an initially empty outer leaflet "
        "pool and omit return during this short pulse."
    )
    carrier: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    capture = parameter(0 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * carrier * inner,
                 per_cycle=[move(1, carrier, occupied), spend(1, inner)])
    deliver = cycle(rate=transit * occupied,
                    per_cycle=[move(1, occupied, carrier), form(1, outer)], publish_extent=True)


occupied = cell.stock(matrix, "ims_stard7_q10", U)
outer = cell.stock(matrix, "omm_oxidized_q10", U)
exchange = QTransfer(carrier=active, inner=ubiquinone, occupied=occupied, outer=outer)
parts: tuple[Component, ...] = (
    exchange,
    Access(pool=active).named("stard7_ims_access"),
)
# Compare ETFDH and PC movement at equal PARL activity. Each
# occupied site withholds a carrier from PC transport and YME1L1.
# Count occupied and delivered Q alongside respiratory Q and QH2.
start: dict[Stock, Quantity] = {occupied: 0 * U, outer: 0 * U}
