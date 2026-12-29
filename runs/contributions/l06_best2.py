"""Optional BEST2 pulse in the same membrane and calcium field as BEST1.

Compare basal passage on and off at low calcium. Follow NCC uptake, KCC2
exchange if supplied, and indirect Na/K pump demand. Count monomers plus
five times both pentamer states. Chloride uses the existing two-sided
budgets and no direct ATP. No voltage, bicarbonate or pH prediction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BestTwo(Component):
    source = (
        "Q8NFU1 row 556129 IDA. PMC7150642 bovine BEST2 supports pentamer "
        "and residual chloride passage. Treat basal opening as a hypothesis "
        "in human. PMC8496536 Table 1 reports human BEST2 230 nM at +100 "
        "mV and BEST1 141 nM at +80 mV in HEK293 cells. Use their rough "
        "ratio on the BEST1 1 U half scale despite voltage differences. "
        "Assume noncooperative calcium response and negligible sequestration."
    )
    subunits: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    maturation = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.1, within=(0, 1))
    relaxation = parameter(2 / T, nonnegative=True)
    passage = parameter(0.2 / (U * T), nonnegative=True)
    _fraction = (ca + basal * (1.63 * U)) / (ca + 1.63 * U)
    assemble = cycle(rate=maturation * subunits / 5,
                     per_cycle=[spend(5, subunits), form(1, closed)])
    activate = flow(source=closed, target=opened, rate=relaxation * _fraction * closed)
    reset = flow(source=opened, target=closed,
                 rate=relaxation * (1 - basal) * (1.63 * U) / (ca + 1.63 * U) * opened)
    enter = flow(source=outside, target=inside, rate=passage * opened * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


subunits = cell.stock(cytosol, "best2_subunits", U)
closed = cell.stock(cytosol, "surface_closed_best2", U)
opened = cell.stock(cytosol, "surface_open_best2", U)
channel = BestTwo(subunits=subunits, closed=closed, opened=opened,
                  ca=calcium, inside=chloride_in, outside=chloride_out)
parts: tuple[Component, ...] = (channel,)
# Closed cohort as in l12_best1. Borrow assembly and passage scales,
# assume gate relaxation four times faster than insertion.
start: dict[Stock, Quantity] = {subunits: 0 * U, closed: 0 * U, opened: 0 * U}
