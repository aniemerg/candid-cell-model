"""Reactome R-HSA-6786881, TRNT1 in the mitochondrial matrix.

Follow trimmed mt-tRNA Leu(UUR) through three ordered additions. Return
a complete end to the existing TRMT61B/LARS2 competition. Choose a
cohort unmarked at A58 without requiring universal order of modification.
Partial ends retain each C already incorporated when ATP is scarce.
One PPi is released per incorporation, two CTP and one ATP per complete
end. CTP competes directly with POLRMT downstream of SLC25A36.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_slc25a36 import ctp_m
from runs.contributions.l03_trmt61b import trna
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCtpAccess(Component):
    source = "Retain the common 3/T ceiling as other tRNAs join Leu and POLRMT."
    ctp: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ctp, capacity=ceiling * ctp, grant=proportional)


class MatrixEndCompletion(Component):
    source = (
        "EC 2.7.7.72. Borrow POLRMT addition scale, 1/T at unit enzyme "
        "and nucleotide amounts. Assume dilute equivalent end classes, "
        "fast enzyme reuse, and a common CTP ceiling of three unit "
        "demands per T counting POLRMT and both TRNT1 cytidylations."
    )
    enzyme: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    add_c = cycle(
        rate=activity * enzyme * initial * ctp,
        per_cycle=[spend(1, initial), spend(1, ctp), form(1, first), form(1, ppi)],
        publish_extent=True,
    )
    add_cc = cycle(
        rate=activity * enzyme * first * ctp,
        per_cycle=[spend(1, first), spend(1, ctp), form(1, second), form(1, ppi)],
        publish_extent=True,
    )
    finish = cycle(
        rate=activity * enzyme * second * atp,
        per_cycle=[spend(1, second), spend(1, atp), form(1, mature), form(1, ppi)],
        publish_extent=True,
    )


active, cut, first, second = (
    cell.stock(matrix, name, U) for name in (
        "active_trnt1", "mt_leu_uur_trimmed", "mt_leu_uur_plus_c", "mt_leu_uur_plus_cc",
    )
)
completion = MatrixEndCompletion(enzyme=active, initial=cut, first=first, second=second,
                                 mature=trna, ctp=ctp_m, atp=atp_m, ppi=ppi)
parts: tuple[Component, ...] = (
    completion, MatrixCtpAccess(ctp=ctp_m),
    synthesis(active, 0.05 * U / T, source="Assume effective delivery balances 1 U matrix TRNT1."),
    degradation(active, 0.05 / T, source="Borrow TRMT61B mean life of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, cut: 0 * U, first: 0 * U, second: 0 * U}
