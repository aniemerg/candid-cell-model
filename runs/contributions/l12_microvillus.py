"""Optional epithelial context for the same tracked motor cohort."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l12_myo1a import cortical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MicrovillusResidence(Component):
    source = (
        "Q9UBC5 R03 IDA rows 734451 (microvillus), 734454 (brush border) "
        "and 734461 (cortical actin). In this illustrative epithelial case "
        "assume pre-existing projections. Split recruited motor into mobile "
        "cortical and microvillus-resident fractions. Only mobile motor "
        "participates in general cortical exchange. Residence, obligatory "
        "return via mobile motor and both rates are hypothetical. Set entry "
        "to zero for a cell without projections."
    )
    mobile: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    # Assume a common first-order capacity for entry and release to cytosol.
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(mobile, capacity=ceiling * mobile, grant=proportional)
    entry = parameter(0.35 / T, nonnegative=True)
    exit_rate = parameter(0.15 / T, nonnegative=True)
    enter = flow(source=mobile, target=resident, rate=entry * mobile, publish_total=True)
    leave = flow(source=resident, target=mobile, rate=exit_rate * resident, publish_total=True)


resident = cell.stock(cytosol, "myo1a_microvillus", U)
residence = MicrovillusResidence(mobile=cortical, resident=resident)
parts: tuple[Component, ...] = (residence,)
start: dict[Stock, Quantity] = {resident: 0 * U}
