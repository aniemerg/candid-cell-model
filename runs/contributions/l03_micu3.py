"""Optional neuronal-like MICU3 cohort on the existing matrix calcium route.

Q86XE3 rows 520769 (IPI) and 520772 (IDA). PMID 29725115 found MICU1
association and enhancement in primary cortical neurons. Assume available
MICU1 in the modeled channel pool. Recruitment here means reversible
engagement of a calcium-bound sensor, without modeling disulfide turnover.
As in l03_uniporter, use cytosolic calcium for intermembrane exposure and
bookkeep tethered sensors with the inner membrane on the matrix side.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions import l03_uniporter as m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MICU3Engagement(Component):
    source = (
        "One effective bound calcium per engaged sensor. Association and "
        "release times are both 1 T at reference stocks. Preserve channel "
        "number and return bound ions outside on disengagement. Compare "
        "total imported ions across both routes at matched starting calcium."
    )
    available: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    # Sensitivity shift is assumed, preserving the shared maximal permeability.
    half = parameter(0.5 * U)
    recruit = cycle(
        rate=binding * available * sensor * outside,
        per_cycle=[spend(1, available), spend(1, sensor), spend(1, outside), form(1, engaged)],
    )
    reset = cycle(
        rate=release * engaged,
        per_cycle=[spend(1, engaged), form(1, available), form(1, sensor), form(1, outside)],
    )
    _fourth = outside * outside * outside * outside
    _gate = _fourth / (_fourth + half * half * half * half)
    uptake = cycle(
        rate=m.entry.permeability * engaged * outside * drive * _gate,
        per_cycle=[spend(1, outside), spend(2, drive), form(1, inside)],
        publish_extent=True,
    )


sensor = cell.stock(matrix, "micu3_available", U)
engaged = cell.stock(matrix, "micu3_calcium_engaged_mcu", U)
entry = MICU3Engagement(available=m.channels, sensor=sensor, engaged=engaged,
                        outside=m.calcium, inside=m.matrix_calcium, drive=m.gradient)
supply = synthesis(sensor, 0 * U / T, source="Closed sensor pulse, no ongoing import.")
loss = degradation(sensor, 0.05 / T, source="Assume 20 T free lifetime and protected bound sensor.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (entry, supply, loss,
    SharedDraw(pool=sensor).named("mitochondrial_matrix_micu3_available_shared_draw"))
# Add 0.1 U sensor for a short pulse against the same 1 U channel cohort.
start: dict[Stock, Quantity] = {sensor: 0 * U, engaged: 0 * U}
