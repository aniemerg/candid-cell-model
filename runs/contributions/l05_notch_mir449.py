"""R-HSA-1606561, PMID 21602795 airway epithelium. Resolve a
TNRC6C-dependent exit of the l04_mir449_binding target complex.
The residual direct inactivation stands for other GW182 paralogs.
Set its repression to zero when studying only TNRC6C.
Assume recruitment after target recognition, 1/T at unit TNRC6C
and 1 T residence before escape as for miR-132. Borrow miR-34
0.25/T inactivation, with 2/T combined exits. Sum message and
loaded guide across both target-bound states. Count TNRC6C only
in the second one. Compare free effector for miR-200c and MYC."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import proportional, share
from runs.contributions.l04_mir449_binding import bound
from runs.contributions.l05_mir449 import loaded, inactive
from runs.contributions.l06_mir132 import effector


class TargetEffector(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(held, capacity=ceiling * held, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    repression = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=binding * bound * effector,
                    per_cycle=[spend(1, bound), spend(1, effector), form(1, held)])
    detach = cycle(rate=escape * held,
                   per_cycle=[spend(1, held), form(1, effector), form(1, bound)])
    silence = cycle(rate=repression * held,
                    per_cycle=[spend(1, held), form(1, loaded), form(1, inactive), form(1, effector)],
                    publish_extent=True)


held = cell.stock(cytosol, "notch1_mir449_ago2_tnrc6c", U)
reaction = TargetEffector(
    held=held,
    bound=bound,
    loaded=loaded,
    inactive=inactive,
    effector=effector,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    held: 0 * U,
}
