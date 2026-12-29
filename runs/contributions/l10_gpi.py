"""MAR04381. Limit the two existing l08_glycolysis GPI directions.

Both retain their dependence on the same active P06744 abundance.
As PFKL produces F1,6BP the remaining GPI capacity changes hexose
availability to G6PD and GFPT1. The common divisor preserves the
isolated F6P/G6P equilibrium ratio 0.3 and one phosphate per hexose.
Assume rapid equilibration with negligible sequestration.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l08_glycolysis import entry
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_fbp2 import f6p, fbp


class IsomeraseOccupancy(Component):
    source = (
        "PMID 7024780, in vitro comparison of GPI activities. Borrow "
        "isomerase Km 140 micromolar for both hexoses and F1,6BP Ki "
        "800 micromolar, excluding anomerase constants. Assume 100 "
        "micromolar/U and competitive binding as provisional proxies."
    )
    glucose: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    to_fructose: Flow = reads_flow(U / T)
    to_glucose: Flow = reads_flow(U / T)
    half = parameter(1.4 * U, within=(0.001, 1000))
    ki = parameter(8 * U, within=(0.001, 1000))
    _load = 1 + (glucose + fructose) / half + inhibitor / ki
    forward = control(target=to_fructose, replace=to_fructose.baseline / _load)
    reverse = control(target=to_glucose, replace=to_glucose.baseline / _load)


occupancy = IsomeraseOccupancy(glucose=g6p, fructose=f6p, inhibitor=fbp,
                               to_fructose=entry.forward, to_glucose=entry.backward)
parts: tuple[Component, ...] = (occupancy,)
start: dict[Stock, Quantity] = {}
