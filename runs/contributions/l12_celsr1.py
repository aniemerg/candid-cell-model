"""Q9NYQ6 GO:0005912 and GO:0007266. PMID 22632972, neural plate
junctions implicate Celsr1, Dishevelled, DAAM1 and PDZ-RhoGEF.
Borrow junction-dependent exchange factor recruitment only. The shared
RhoA and DIAPH1 response is an illustrative downstream route, with
no orientation, force or developmental outcome modeled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PolarityContact(Component):
    source = (
        "Count one CELSR1 per competent opposing contact. Represent the "
        "neighbor by finite sites, without a second cell. Pool intermediate "
        "steps as activation of available PDZ-RhoGEF. Assume 1 T recruitment "
        "at unit supply and 2 T mean residence, matching cortical exchange "
        "scales. Deactivation also applies to preloaded active GEF."
    )
    mobile: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=binding * mobile * opposing,
                 per_cycle=[spend(1, mobile), spend(1, opposing), form(1, paired)])
    split = cycle(rate=release * paired,
                  per_cycle=[spend(1, paired), form(1, mobile), form(1, opposing)])
    activate = flow(source=reserve, target=available, rate=activation * paired * reserve)
    retire = flow(source=available, target=reserve, rate=reset * available)


mobile = cell.stock(cytosol, "surface_celsr1", U)
opposing = cell.stock(cytosol, "opposed_celsr1_capacity", U)
paired = cell.stock(cytosol, "junctional_celsr1", U)
reserve = cell.stock(cytosol, "rhoa_gef_reserve", U)
contact = PolarityContact(mobile=mobile, opposing=opposing, paired=paired, reserve=reserve, available=gef)
parts: tuple[Component, ...] = (contact,)
# Optional neighbor and reserve. Total reserve + active stays fixed over the pulse.
start: dict[Stock, Quantity] = {mobile: 1 * U, opposing: 0 * U, paired: 0 * U, reserve: 0 * U}
