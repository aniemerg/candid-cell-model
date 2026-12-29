"""Mitotic cortex after nuclear envelope breakdown. Nat Cell Biol
3:1069 (2001) supports LGN-NuMA binding. PMC6037482 supports local
dynein-dynactin recruitment by NuMA in human mitotic cells. Resolve
individual recruitment units without estimating force or spindle angle.
Interphase hepatocyte half-lives do not set mitotic exchange rates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalMotor(Component):
    source = (
        "Use prepositioned GPSM2 with G-alpha-i-GDP retained. Count "
        "one available NuMA dimer contact per docking unit. Assume one "
        "dynein and dynactin per productive site as for BICD2 and "
        "ordered disassembly. Borrow 1 T unit encounters and 2 T "
        "residences. No ATPase cycle inferred from occupancy alone."
    )
    numa: Stock = reads_amount(U)
    cortex: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(anchored, capacity=limit * anchored, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * numa * cortex,
                 per_cycle=[move(1, numa, anchored), spend(1, cortex)])
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, numa), form(1, cortex)])
    load = cycle(rate=recruit * anchored * motor * adaptor,
                 per_cycle=[move(1, anchored, recruited), spend(1, motor), spend(1, adaptor)],
                 publish_extent=True)
    leave = cycle(rate=release * recruited,
                  per_cycle=[move(1, recruited, anchored), form(1, motor), form(1, adaptor)])


numa, cortex, anchored, recruited = (
    cell.stock(cytosol, name, U) for name in (
        "mitotic_numa1_dimers", "cortical_gpsm2_gai_gdp_sets",
        "cortical_gpsm2_numa", "cortical_numa_dynein_dynactin",
    )
)
parts: tuple[Component, ...] = (
    # The dimer pool is now also spent by the CDK1 mark of l06b_numa_cdk1,
    # R-HSA-380278, which holds marked dimers off the cortex until kinase
    # activity falls. Cortical recruitment below and that mark both draw on
    # it, so it needs one shared ceiling, declared with the stock. No
    # import of that module is added here.
    Access(pool=numa).named("mitotic_numa1_dimer_access"),
    CorticalMotor(numa=numa, cortex=cortex, anchored=anchored,
                  motor=dynein, adaptor=dynactin, recruited=recruited),
)
# Compare kinetochore corona loading at equal mitotic site supply.
# Both cortical NuMA states retain GPSM2. Only recruited retains motors.
start: dict[Stock, Quantity] = {s: 0 * U for s in (numa, cortex, anchored, recruited)}
