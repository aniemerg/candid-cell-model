"""R-HSA-9837212. Popow et al. RNA 21:1873 (2015), human cells.

Treat 16S and ND6 as alternative granule clients. Binding and abnormal
processing on loss support a maturation role. Assume one client per
FASTKD2 and release after partner-mediated processing. No intrinsic
nuclease activity assigned. Count RNA body equivalents, ignoring excised
ends. The extra 16S cohort enters before TRMT61B as a modeling choice.
Processed ND6 is accessible to FASTK. Existing inputs bypass this delay.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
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


class MatrixUridineIsomerization(Component):
    source = (
        "Q96CM3 PMIDs 27974379 and 41136621. Choose human mt-16S "
        "U1397 for matrix RPUSD4. The generic 5S annotation does "
        "not supply a mitochondrial 5S substrate. Assume competition "
        "between isomerization and retirement of unmodified bodies. "
        "Borrow RPUSD3 unit half-response and one turnover/T. "
        "Assume slow 5 T mean wait for quality-control loss."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    loss = parameter(0.2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    isomerize = flow(source=substrate, target=product,
                     rate=turnover * enzyme * substrate / (1 * U + substrate), publish_total=True)
    retire = flow(source=substrate, target=retired, rate=loss * substrate, publish_total=True)


rpusd4 = cell.stock(matrix, "active_rpusd4", U)
before = cell.stock(matrix, "rnr2_before_psi1397", U)
retired = cell.stock(matrix, "retired_unmarked_rnr2", U)
factor, pre16, pre6, bound16, bound6 = (
    cell.stock(matrix, name, U) for name in (
        "free_fastkd2", "rnr2_before_fastkd2", "nd6_before_fastkd2",
        "fastkd2_rnr2", "fastkd2_nd6",
    )
)
large = ClientProcessing(factor=factor, precursor=pre16, bound=bound16, product=before).named("fastkd2_16s")
nd6 = ClientProcessing(factor=factor, precursor=pre6, bound=bound6, product=free).named("fastkd2_message")
# At matched pre16 pulse, vary RPUSD4 and compare TRMT61B input.
# FASTKD2 release equals residual before + retired + isomerizations.
parts: tuple[Component, ...] = (
    MatrixUridineIsomerization(enzyme=rpusd4, substrate=before, product=rrna, retired=retired),
    synthesis(rpusd4, 0.05 * U / T, source="Balance unit granule-competent enzyme."),
    degradation(rpusd4, 0.05 / T, source="Borrow RPUSD3 lifetime."),
    large, nd6, GranuleAccess(factor=factor),
    synthesis(factor, 0.05 * U / T, source="Balance unit RNA-free FASTKD2 delivery."),
    degradation(factor, 0.05 / T, source="Borrow FASTK mean free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    rpusd4: 1 * U, before: 0 * U, retired: 0 * U,
    factor: 1 * U, pre16: 0 * U, pre6: 0 * U, bound16: 0 * U, bound6: 0 * U,
}
