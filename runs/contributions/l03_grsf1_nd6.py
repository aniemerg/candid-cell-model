"""Q12849 mitochondrial isoform. PMID 23473033 human cells
supports preferential association of GRSF1 with ND6 mRNA.
Test a reversible granule residence of released ND6 outside the
noncoding RNA pathway. No direct catalytic effect, obligatory
contact with FASTK or quadruplex unwinding on ND6 inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_fastk import free
from runs.contributions.l03_grsf1 import factor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Nd6Residence(Component):
    source = (
        "Assume a single GRSF1 site per ND6 message, unit encounter "
        "and 1 T residence by analogy to FASTK. Withhold the occupied "
        "message from nuclease, translation and FASTK until release."
    )
    factor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * factor * template,
                    per_cycle=[move(1, template, held), spend(1, factor)])
    depart = cycle(rate=release * held,
                   per_cycle=[move(1, held, template), form(1, factor)], publish_extent=True)


held = cell.stock(matrix, "grsf1_mt_nd6", U)
parts: tuple[Component, ...] = (Nd6Residence(factor=factor, template=free, held=held),)
# At fixed ND6 input compare FASTK recruitment across noncoding
# RNA loads. Count this state once in both GRSF1 and ND6 totals.
# Only released GRSF1 can engage the degradosome delivery route.
start: dict[Stock, Quantity] = {held: 0 * U}
