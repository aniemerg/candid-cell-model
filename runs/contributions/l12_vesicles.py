"""Illustrative redistribution of one generic, conserved vesicle cohort."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l12_myo1a import cortical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VesicleLocalization(Component):
    source = (
        "R03 Q9UBC5 rows 734445 (GO:0051648, IMP, vesicle localization) and "
        "734461 (GO:0030864, IDA, cortical actin cytoskeleton). Hypothesize "
        "that cortical MYO1A increases the rate of localization near the cortex "
        "above a basal rate. The direction and destination are assumptions. "
        "No cargo identity, direct binding or transport mechanism is inferred. "
        "All rates are synthetic and the motor is read without consumption."
    )
    motor: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    enhancement = parameter(0.6 / (U * T), nonnegative=True)
    escape = parameter(0.3 / T, nonnegative=True)
    localize = flow(
        source=dispersed, target=peripheral,
        rate=(basal + enhancement * motor) * dispersed, publish_total=True,
    )
    disperse = flow(
        source=peripheral, target=dispersed, rate=escape * peripheral, publish_total=True,
    )


dispersed = cell.stock(cytosol, "myo1a_cohort_dispersed", U)
peripheral = cell.stock(cytosol, "myo1a_cohort_cortex_proximal", U)
localization = VesicleLocalization(motor=cortical, dispersed=dispersed, peripheral=peripheral)
parts: tuple[Component, ...] = (localization,)
# Follow one initially dispersed unit, independent of background vesicle abundance.
# By construction this cohort is disjoint from the MYO6 surface/internal cohort.
start: dict[Stock, Quantity] = {dispersed: 1 * U, peripheral: 0 * U}
