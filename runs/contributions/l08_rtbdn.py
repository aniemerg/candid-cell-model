"""Retinal interface only. Q9BSG5 rows 875920 and 880119 are IBA.
doi:10.1096/fj.202601497RR places secreted retbindin at the outer
retinal interface. Treat as a reversible extracellular buffer. Reuse
the RFVT2, RFK and FMN pools in l08_riboflavin for uptake and processing.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_riboflavin import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FlavinPulse(Component):
    source = (
        "Assume one binding site per retbindin, capture over 1 T at "
        "unit inputs and 4 T residence. No obligate carrier handoff."
    )
    buffer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=binding * buffer * outside,
                    per_cycle=[move(1, outside, bound), spend(1, buffer)])
    free = cycle(rate=release * bound,
                 per_cycle=[move(1, bound, outside), form(1, buffer)])


rtbdn = cell.stock(cytosol, "external_rtbdn", U)
bound = cell.stock(cytosol, "external_rtbdn_riboflavin", U)
pulse = FlavinPulse(buffer=rtbdn, bound=bound, outside=outside)
parts: tuple[Component, ...] = (pulse, Access(pool=outside).named("riboflavin_bath_access"))
start: dict[Stock, Quantity] = {rtbdn: 0 * U, bound: 0 * U}
