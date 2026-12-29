"""R-HSA-9837212. Popow et al. RNA 21:1873 (2015), human cells.

Treat 16S and ND6 as alternative granule clients. Binding and abnormal
processing on loss support a maturation role. Assume one client per
FASTKD2 and release after partner-mediated processing. No intrinsic
nuclease activity assigned. Count RNA body equivalents, ignoring excised
ends. The extra 16S cohort enters before TRMT61B as a modeling choice.
Processed ND6 is accessible to FASTK. Existing inputs bypass this delay.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_fastk import free
from runs.contributions.l03_trmt61b import rrna
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClientProcessing(Component):
    source = (
        "Borrow FASTK binding and release at 1/T for unit inputs. "
        "Assume equal client affinities and fast downstream folding. "
        "Each occupied particle withholds a factor from the other RNA."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    residence_exit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * factor * precursor,
                 per_cycle=[spend(1, factor), spend(1, precursor), form(1, bound)])
    release = cycle(rate=residence_exit * bound,
                    per_cycle=[spend(1, bound), form(1, factor), form(1, product)],
                    publish_extent=True)


class GranuleAccess(Component):
    source = "Allow both unit capture rates and free turnover below a 3/T ceiling."
    factor: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(factor, capacity=limit * factor, grant=proportional)


factor, pre16, pre6, bound16, bound6 = (
    cell.stock(matrix, name, U) for name in (
        "free_fastkd2", "rnr2_before_fastkd2", "nd6_before_fastkd2",
        "fastkd2_rnr2", "fastkd2_nd6",
    )
)
large = ClientProcessing(factor=factor, precursor=pre16, bound=bound16, product=rrna).named("fastkd2_16s")
nd6 = ClientProcessing(factor=factor, precursor=pre6, bound=bound6, product=free).named("fastkd2_message")
parts: tuple[Component, ...] = (
    large, nd6, GranuleAccess(factor=factor),
    synthesis(factor, 0.05 * U / T, source="Balance unit RNA-free FASTKD2 delivery."),
    degradation(factor, 0.05 / T, source="Borrow FASTK mean free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    factor: 1 * U, pre16: 0 * U, pre6: 0 * U, bound16: 0 * U, bound6: 0 * U,
}
