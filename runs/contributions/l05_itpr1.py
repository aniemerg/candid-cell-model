"""A sparse ITPR1 cohort can return stored Ca to the shared cytosol.

R03 Q14643 rows 423235-6 (IDA, IMP) and GO:0070679. PMC4850551,
tetramer occupancy work in DT40 and HEK-derived cells, motivates four
occupied sites for opening. Approximate four independent equivalent
sites at rapid equilibrium. Assume permissive calcium regulation and a
sufficiently small channel cohort that bound IP3 is negligible.

Supply folded subunits and an initial store pulse alongside IP3 production
in l05_bdkrb2. Compare assembly at equal subunit totals. Count four
subunits per closed or open channel. Follow l10_serca pump uptake extent
and the shared ATP budget. No physiological timing or voltage prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l10_serca import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ip3Release(Component):
    source = (
        "Q14643 GO:0005220. Pool sequential assembly into a first-order "
        "conversion of available subunit equivalents. Synthetic 1 T assembly "
        "and open residence, site midpoint 0.1 U of the potential 1 U IP3 "
        "pulse. Assume outward store drive, using HRC's shared allocation."
    )
    single: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    cytoplasm: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    midpoint = parameter(0.1 * U, within=(0.001, 1000))
    activation = parameter(2 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    conductance = parameter(10 / (U * T), nonnegative=True)
    occupancy = ligand / (ligand + midpoint)
    assemble = cycle(
        rate=assembly * single / 4,
        per_cycle=[spend(4, single), form(1, closed)],
        publish_extent=True,
    )
    gate = flow(
        source=closed, target=opened,
        rate=activation * closed * occupancy * occupancy * occupancy * occupancy,
    )
    shut = flow(source=opened, target=closed, rate=closing * opened)
    # At 0.01 U open channels assume a 0.1/T fractional store release.
    release = flow(
        source=store, target=cytoplasm, rate=conductance * opened * store, publish_total=True,
    )


single = cell.stock(cytosol, "reticular_itpr1_subunits", U)
closed = cell.stock(cytosol, "itpr1_closed_tetramers", U)
opened = cell.stock(cytosol, "itpr1_open_tetramers", U)
channel = Ip3Release(
    single=single, closed=closed, opened=opened, ligand=ip3, store=stored, cytoplasm=calcium,
)
parts: tuple[Component, ...] = (channel,)
# No imposed ITPR1 in the reference. Hold the supplied cohort over this pulse.
start: dict[Stock, Quantity] = {single: 0 * U, closed: 0 * U, opened: 0 * U}
