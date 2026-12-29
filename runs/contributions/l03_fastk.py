"""R-HSA-9837087. FASTK in mitochondrial RNA granules, PMID 25704814.

Cultured-cell and mouse data link FASTK binding to ND6 RNA retention
and complex I activity. Collapse multiple contacts into a protecting
unit. Follow an additional processed transcript cohort. Omit precursor
trimming. Reserve complementary complex I components in a finite
ND6-deficient set. After ND6 incorporation pass that set to DMAC1 for
distal-arm completion. The order is bookkeeping, with no direct FASTK
or DMAC1 interaction with the ND6 protein implied.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_dmac1 import immature
from runs.contributions.l03_matrix_decay import enzyme
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l06_mterf4 import mature_large
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nd6Protection(Component):
    source = (
        "Borrow matrix message decay at 0.05/T per unit degradosome. "
        "Assume complete protection while occupied, 1 T mean residence "
        "and 1 T capture at 1 U factor. Limit concurrent free exits to "
        "twice that reference rate. Count RNA equivalents through loss."
    )
    factor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    decay = parameter(0.05 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    factor_access = share(factor, capacity=ceiling * factor, grant=proportional)
    rna_access = share(free, capacity=ceiling * free, grant=proportional)
    capture = cycle(rate=association * factor * free,
                    per_cycle=[spend(1, factor), spend(1, free), form(1, bound)])
    recycle = cycle(rate=release * bound,
                    per_cycle=[spend(1, bound), form(1, free), form(1, factor)])
    digest = flow(source=free, target=fragments, rate=decay * nuclease * free)


class Nd6Incorporation(Component):
    source = (
        "Assume equal template access during rapid exchange, using "
        "TRMT61B module translation scale with implicit energy and "
        "insertion. Reserve one ND6 per partner set at the DMAC1 rate."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nd6: Stock = reads_amount(U)
    missing: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    translate = cycle(
        rate=activity * (free + bound) * ssu * lsu * substrate,
        per_cycle=[spend(1, substrate), form(1, nd6)], publish_extent=True,
    )
    reserve = cycle(
        rate=joining * nd6 * missing,
        per_cycle=[spend(1, nd6), spend(1, missing), form(1, complete)], publish_extent=True,
    )


factor, free, bound, fragments, nd6, missing = (
    cell.stock(matrix, name, U) for name in (
        "mitochondrial_fastk", "mt_nd6_mrna", "fastk_mt_nd6",
        "lost_nd6_message_equivalents", "new_mt_nd6_subunit", "complex_i_sets_awaiting_nd6",
    )
)
protection = Nd6Protection(factor=factor, free=free, bound=bound, nuclease=enzyme, fragments=fragments)
assembly = Nd6Incorporation(free=free, bound=bound, ssu=small, lsu=mature_large, substrate=material,
                            nd6=nd6, missing=missing, complete=immature)
parts: tuple[Component, ...] = (
    protection, assembly,
    synthesis(factor, 0.05 * U / T, source="Assume balanced matrix FASTK delivery at 1 U."),
    degradation(factor, 0.05 / T, source="Borrow free GRSF1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    factor: 1 * U, free: 0 * U, bound: 0 * U, fragments: 0 * U, nd6: 0 * U, missing: 0 * U,
}
