"""Calcium-dependent MYH9 tail occupancy draws on the ezrin sensor.

P25815. PMC3346139 measured S100P binding to human nonmuscle
myosin tails in 0.5 mM calcium (IIA Kd 430 ± 210 nM, IIB 7800 ±
4200 nM). Select the stronger IIA contact. No conversion to arbitrary
cell U, no inference about filament size. Supply exposed tail sites
only. Compare ezrin opening and resulting ACTB occupancy at fixed
sensor dimer and calcium with increasing tail availability. Include
one tail site and one sensor dimer per complex in their totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ezr import sensor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailCapture(Component):
    source = (
        "Assume a single dimer footprint. Match l12_ezr unit encounter, "
        "2 T residence and buffered rapid calcium binding at 1 U midpoint "
        "so sensor partition depends on site supply alone."
    )
    ca: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * site * dimer * ca / (1 * U + ca),
                    per_cycle=[move(1, site, bound), spend(1, dimer)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, site), form(1, dimer)])


tail = cell.stock(cytosol, "myh9_exposed_tail", U)
occupied = cell.stock(cytosol, "myh9_s100p_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=sensor).named("s100p_dimer_access"),
    TailCapture(ca=calcium, dimer=sensor, site=tail, bound=occupied).named("s100p_tailcapture"),
)
start: dict[Stock, Quantity] = {tail: 0 * U, occupied: 0 * U}
