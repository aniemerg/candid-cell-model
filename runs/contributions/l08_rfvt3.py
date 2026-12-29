"""Q9NQ40. Human RFVT3 in HEK293T cells at pH 7.5 had apparent
Km 1.1 µM (doi:10.1038/s41467-025-59255-7 Fig 1). Keep distinct
from the 0.98 µM packet value. Fig 4 reports proton influx in RFVT3
proteoliposomes at acidic pH. Represent the proton-assisted component
only, using the neutral-pH affinity as a proxy at 1 µM/U.

Optional intestinal apical cohort. Use the shared bath as lumen
with retbindin and RFVT2 absent for an isolated intestinal pulse.
Cytosolic RFK traps incoming vitamin as FMN, feeding BLVRB and IYD.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_riboflavin import outside, inside
from runs.contributions.l10_mct1 import h_out, h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidAssistedUptake(Component):
    source = (
        "Assume one proton per uptake as a provisional coupling ratio "
        "and a 1 U proton midpoint without pH calibration. Borrow RFVT2 "
        "1/T turnover. Short inward pulse without reverse transport."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    km = parameter(1.1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(rate=turnover * carrier * bath / (bath + km) * outer / (outer + 1 * U),
                   per_cycle=[move(1, bath, vitamin), move(1, outer, inner)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_rfvt3", U)
route = AcidAssistedUptake(carrier=carrier, bath=outside, vitamin=inside, outer=h_out, inner=h_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional pre-existing apical cohort."),
    degradation(carrier, 0.1 / T, source="Borrow RFVT2 synthetic 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
