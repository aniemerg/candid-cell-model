"""Human-GEM MAR04665 RHEA:34768. PMID 2201683 reports glycine
dependence and activity with rabbit mitochondrial SHMT. Transfer
that requirement to human P34897. Its biphasic kinetics include
a 0.4 s burst half-time and about 1 h to completion in the slower
phase. Neither maps directly to steady human matrix turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_mthfd2l import methenyl
from runs.contributions.l03_matrix_mthfs import store
from runs.contributions.l07_shmt2 import shmt2, glycine


class MatrixFormylStorage(Component):
    source = (
        "Use existing SHMT2 tetramer turnover and glycine 1 U scale. "
        "Assume a minor side flux at 5% of the main turnover ceiling "
        "with methenyl midpoint 1 U. Ignore occupancy feedback on "
        "serine production. Buffer water and H+."
    )
    tetramer: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    k = parameter(0.05 / T, nonnegative=True)
    open_ring = flow(source=ring, target=stored,
                     rate=k * tetramer * glycine / (1 * U + glycine) * ring / (1 * U + ring),
                     publish_total=True)


route = MatrixFormylStorage(tetramer=shmt2, glycine=glycine, ring=methenyl, stored=store)
parts: tuple[Component, ...] = (route,)
# At matched methenyl supply vary glycine. Each passage diverts a C1
# from MTHFD2L ring opening to the 5-formyl isomer. MTHFS return
# retains that C1 at a cost of one ATP with no net glycine debit.
start: dict[Stock, Quantity] = {}
