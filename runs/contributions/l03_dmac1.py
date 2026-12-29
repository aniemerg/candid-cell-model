"""Resolve maturation of one distal membrane arm cohort before ACP allocation.

Q96GE9 row 611419 (IMP). Stroud et al., doi:10.1038/nature19754,
human cell proteomics and native gels, implicate DMAC1 in distal arm
assembly. Assume transient action on partner sets at the matrix-associated
inner membrane. This is a bookkeeping order. No assembly factor is
retained in mature complex I. ATP5SL and other required inputs are implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DistalArmMaturation(Component):
    source = (
        "Assume one effective DMAC1 site per intermediate, 1 T capture "
        "at unit free amounts and 1 T residence. Share free sites with "
        "retirement up to 2/T as for NDUFAB1. Rates are illustrative."
    )
    factor: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(factor, capacity=ceiling * factor, grant=proportional)
    recruit = cycle(rate=binding * factor * immature,
                    per_cycle=[spend(1, factor), spend(1, immature), form(1, bound)])
    complete = cycle(rate=maturation * bound,
                     per_cycle=[spend(1, bound), form(1, factor), form(1, ready)],
                     publish_extent=True)


factor = cell.stock(matrix, "available_dmac1", U)
immature = cell.stock(matrix, "complex_i_immature_distal_arm_sets", U)
bound = cell.stock(matrix, "dmac1_occupied_sites", U)
before_a6 = cell.stock(matrix, "dmac1_sets_before_ndufa6", U)
assembly = DistalArmMaturation(factor=factor, immature=immature, bound=bound, ready=before_a6)
supply = synthesis(factor, 0.05 * U / T, source="Balance loss at a 0.5 U free factor pool.")
loss = degradation(factor, 0.1 / T, source="Borrow NDUFA8 free lifetime of 10 T.")
parts: tuple[Component, ...] = (assembly, supply, loss)
# Move 1 U of partners to immature for a cohort comparison, holding
# l10_complex_i.core_supply fixed. Immature + bound + completion extent
# is conserved. New completions still require A6, both ACP and A8.
start: dict[Stock, Quantity] = {before_a6: 0 * U, factor: 0.5 * U, immature: 0 * U, bound: 0 * U}
