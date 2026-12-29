"""Vary a closed REM2 pulse at fixed Cav1.2 assembly and opening drive.

Use l08_cavassembly's opening comparison and follow l12_cav12.pulse.enter.
Count bound among the surface pore states before opening. With zero
opening drive, binding alone has no calcium flux. No membrane voltage
or current calibration is implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_cavassembly import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rem2Occupancy(Component):
    source = (
        "Q8IYK8 row 870117 (IBA, channel regulation). PMID 22590648 "
        "recombinant Cav1.2 currents support beta-dependent inhibition "
        "by Rem2. Extrapolate from beta2a to the model beta4 complex. "
        "Represent suppression by reversible occupancy before opening, "
        "with no beta removal or trafficking change. Use one effective "
        "binding-competent REM2 per channel, nucleotide state implicit. "
        "Assume 1/T capture at 0.5 U factor to match the opening pulse, "
        "2 T residence and proportional sharing above 4/T."
    )
    closed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(closed, capacity=ceiling * closed, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * closed * free,
        per_cycle=[spend(1, closed), spend(1, free), form(1, bound)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, closed)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "available_rem2", U)
bound = cell.stock(cytosol, "rem2_bound_cpx8876", U)
occupancy = Rem2Occupancy(closed=surface, free=free, bound=bound)
parts: tuple[Component, ...] = (occupancy,)
# Only an explicitly supplied REM2 cohort competes. No net turnover over 4 T.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
