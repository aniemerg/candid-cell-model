"""R-HSA-9985671. PMC6302244 human single-molecule elongation.
TEFM reduced frequency and duration of long pauses (>4 s) while
pause-free rates were similar (23-24 nt/s under 5-9 pN assisting
force). Use direction only. No mapping from applied force or s to T.
Leave both l03_lsp pause-free transit rates unchanged.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_lsp import elongating, assisted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LongPause(Component):
    source = (
        "Represent one effective long-pause class before Glu-ND6 "
        "delivery. Without TEFM assume entry and return on the 2 T "
        "transit scale. With TEFM halve entry and double recovery. "
        "No exchange of bound factors during the pause."
    )
    moving: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    stall = parameter(0.5 / T, nonnegative=True)
    restart = parameter(0.5 / T, nonnegative=True)
    stop = flow(source=moving, target=paused, rate=stall * moving, publish_total=True)
    resume = flow(source=paused, target=moving, rate=restart * paused)


alone = cell.stock(matrix, "light_polrmt_long_pause", U)
held = cell.stock(matrix, "light_tefm_polrmt_long_pause", U)
parts: tuple[Component, ...] = (
    LongPause(moving=elongating, paused=alone).named("light_pause_alone"),
    LongPause(moving=assisted, paused=held, stall=0.25 / T,
              restart=1 / T).named("light_pause_tefm"),
    Access(pool=assisted).named("light_tefm_travel_access"),
)
# Compare transcript arrival over a fixed early interval as TEFM
# varies. Count one POLRMT in either pause and two TEFM chains in
# held. Pausing adds residence without creating a second transcript.
start: dict[Stock, Quantity] = {alone: 0 * U, held: 0 * U}
