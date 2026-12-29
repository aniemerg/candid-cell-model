"""P01040. PMID 7575465 reports recombinant human cystatin A
association with papain and cathepsin L in the range 3–5e6 M^-1 s^-1
and Kd around 1e-11 to 1e-13 M. Compare the existing hurpin value
4.6e5 M^-1 s^-1 (PMID 12809493). Assume both inhibitors can access
the optional cytosolic enzyme cohort. Leave lysosomal CTSL untouched.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_serpinb13 import enzyme, inhibition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StefinBinding(Component):
    source = (
        "Approximate the association ratio by eight despite different "
        "assays. Use 1:1 occupancy and assume slow reversible escape "
        "at 0.01/T without a molarity conversion. Cap combined binding "
        "at the sum of unit inhibitor hazards. No turnover over the "
        "short l09_serpinb13 exposure."
    )
    free: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    relative = parameter(8, nonnegative=True)
    off = parameter(0.01 / T, nonnegative=True)
    ceiling = parameter(9 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    capture = cycle(rate=relative * inhibition.binding * free * inhibitor,
                    per_cycle=[move(1, free, complexed), spend(1, inhibitor)])
    escape = cycle(rate=off * complexed,
                   per_cycle=[move(1, complexed, free), form(1, inhibitor)])


mobile = cell.stock(cytosol, "cytosolic_csta", U)
bound = cell.stock(cytosol, "csta_ctsl", U)
parts: tuple[Component, ...] = (StefinBinding(free=enzyme, inhibitor=mobile, complexed=bound),)
# At equal initial CTSL compare dynamin cleavage and hurpin trapping.
# Count free, trapped and bound enzyme, and mobile plus bound cystatin.
start: dict[Stock, Quantity] = {mobile: 0 * U, bound: 0 * U}
