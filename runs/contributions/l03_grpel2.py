"""Q8TAA5. PMC11500471 Fig 6c,d. Human protein microscale
thermophoresis under reducing conditions gave GRPEL2 affinities
152 nM without ADP and 942 nM with ADP. Select one dimeric
binding unit and borrow only the dissociation constant ratio.
Resolve GRPEL1-assisted ADP release for ALDH18A1 in l03_grpel1.
No assignment of independent exchange activity to GRPEL2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import motor, bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MotorOccupancy(Component):
    source = (
        "Use 1 U apparent midpoint without ADP and common unit "
        "association slope. Approximate free HSPA9 as nucleotide "
        "free. Sample ADP-bound complexes with the ALDH18A1 cohort "
        "only. Assume motor engagement and exchange pause during "
        "occupancy, without assuming net inhibition in cells."
    )
    factor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ratio = parameter(942 / 152, nonnegative=True)
    capture = cycle(rate=binding * factor * free,
                    per_cycle=[move(1, free, idle), spend(1, factor)])
    leave = cycle(rate=release * idle,
                  per_cycle=[move(1, idle, free), form(1, factor)])
    pause = cycle(rate=binding * factor * loaded,
                  per_cycle=[move(1, loaded, paused), spend(1, factor)])
    resume = cycle(rate=ratio * release * paused,
                   per_cycle=[move(1, paused, loaded), form(1, factor)], publish_extent=True)


factor, idle, paused = (
    cell.stock(matrix, name, U) for name in (
        "available_grpel2_dimer", "grpel2_hspa9", "grpel2_hspa9_adp_aldh18a1",
    )
)
parts: tuple[Component, ...] = (
    MotorOccupancy(factor=factor, free=motor, loaded=bound, idle=idle, paused=paused),
    Access(pool=bound).named("aldh18a1_motor_access"),
    Access(pool=factor).named("grpel2_access"),
    degradation(factor, 0.05 / T, source="Assume free dimer lifetime as for HSPA9 in this pulse."),
)
# Compare ATP5F1B import at equal motor total with GRPEL2 added.
# Count both complexes once in motor and dimer totals. The paused
# cohort additionally contains one ADP and one ALDH18A1.
start: dict[Stock, Quantity] = {factor: 0 * U, idle: 0 * U, paused: 0 * U}
