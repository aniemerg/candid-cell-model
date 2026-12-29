"""R-HSA-1912363 and PMC6586597 support miR-200c target selection
in a competent mesothelial context. Resolve the C guide only.
Capture the same loaded AGO2 as CDH11 and one TNRC6C from the
MeCP2 route. Count one NOTCH1 message out of circulation while
bound. Assume mutually exclusive target occupancy with miR-34/449,
no direct cleavage. Borrow l06_mir132 capture and dissociation,
l04_mir34 inactivation and shared-style 2/T bound exit capacity.
Compare CDH11 delivery and MeCP2 translation at matched guide
and TNRC6C pulses as NOTCH1 transcription changes."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import share, proportional
from runs.contributions.l06_cdh11 import loaded
from runs.contributions.l06_mir132 import effector
from runs.contributions.l05_mir449 import message, inactive


class NotchCapture(Component):
    source = __doc__
    bound: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    repression = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=binding * loaded * message * effector,
                    per_cycle=[spend(1, loaded), spend(1, message), spend(1, effector), form(1, bound)])
    restore = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, loaded), form(1, message), form(1, effector)])
    silence = cycle(rate=repression * bound,
                    per_cycle=[spend(1, bound), form(1, loaded), form(1, inactive), form(1, effector)],
                    publish_extent=True)


bound = cell.stock(cytosol, "notch1_mir200c_ago2_tnrc6c", U)
reaction = NotchCapture(
    bound=bound,
    loaded=loaded,
    message=message,
    effector=effector,
    inactive=inactive,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    bound: 0 * U,
}
