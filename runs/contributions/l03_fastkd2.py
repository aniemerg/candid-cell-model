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
from runs.contributions.l09_turnover import Access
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


class LargeClientProcessing(Component):
    source = (
        "Q9NPE2, PMID 27667664 human functional module. Assume "
        "NGRN availability favors productive 16S handoff from "
        "FASTKD2. No direct catalytic role or fixed six-protein "
        "stoichiometry inferred. Use 1 U midpoint, residual 0.1/T "
        "and matched 1/T release at 1 U NGRN. Allow competing "
        "0.2/T body loss as for the downstream unmodified RNA."
    )
    factor: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    gain = parameter(1.8 / T, nonnegative=True)
    loss = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=association * factor * precursor,
                 per_cycle=[spend(1, factor), spend(1, precursor), form(1, bound)])
    release = cycle(rate=(basal + gain * support / (1 * U + support)) * bound,
                    per_cycle=[spend(1, bound), form(1, factor), form(1, product)], publish_extent=True)
    discard = cycle(rate=loss * bound,
                    per_cycle=[spend(1, bound), form(1, factor), form(1, retired)], publish_extent=True)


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
    protector: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    loss = parameter(0.2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    # O75127, PMID 29617655 mouse heart and muscle. Transfer
    # 16S stabilization to humans as a hypothesis. Keep catalysis
    # with RPUSD4. Use equal affinities for both substrates and
    # prevent loss during occupancy, without assigning an obligatory
    # binding order or a nuclease role on Leu tRNAs.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    _capacity = turnover * enzyme / (1 * U + substrate + protected)
    capture = cycle(rate=binding * protector * substrate,
                    per_cycle=[spend(1, protector), spend(1, substrate), form(1, protected)])
    leave = cycle(rate=release * protected,
                  per_cycle=[spend(1, protected), form(1, protector), form(1, substrate)])
    assisted = cycle(rate=_capacity * protected,
                     per_cycle=[spend(1, protected), form(1, protector), form(1, product)],
                     publish_extent=True)
    isomerize = flow(source=substrate, target=product,
                     rate=_capacity * substrate, publish_total=True)
    retire = flow(source=substrate, target=retired, rate=loss * substrate, publish_total=True)


ptcd1 = cell.stock(matrix, "free_ptcd1", U)
protected = cell.stock(matrix, "ptcd1_rnr2", U)
rpusd4 = cell.stock(matrix, "active_rpusd4", U)
before = cell.stock(matrix, "rnr2_before_psi1397", U)
retired = cell.stock(matrix, "retired_unmarked_rnr2", U)
factor, pre16, pre6, bound16, bound6 = (
    cell.stock(matrix, name, U) for name in (
        "free_fastkd2", "rnr2_before_fastkd2", "nd6_before_fastkd2",
        "fastkd2_rnr2", "fastkd2_nd6",
    )
)
ngrn = cell.stock(matrix, "available_matrix_ngrn", U)
early_loss = cell.stock(matrix, "retired_pre_fastkd2_rnr2", U)
large = LargeClientProcessing(factor=factor, support=ngrn, precursor=pre16,
                              bound=bound16, product=before, retired=early_loss).named("fastkd2_16s")
nd6 = ClientProcessing(factor=factor, precursor=pre6, bound=bound6, product=free).named("fastkd2_message")
# At matched pre16 pulse, vary RPUSD4 and compare TRMT61B input.
# FASTKD2 release equals free + protected + retired + both isomerizations.
parts: tuple[Component, ...] = (
    Access(pool=ptcd1).named("free_ptcd1_access"),
    Access(pool=protected).named("ptcd1_rnr2_access"),
    synthesis(ptcd1, 0.05 * U / T, source="Assume unit balanced free factor supply."),
    degradation(ptcd1, 0.05 / T, source="Borrow free FASTKD2 lifetime."),
    MatrixUridineIsomerization(protector=ptcd1, protected=protected,
                               enzyme=rpusd4, substrate=before, product=rrna, retired=retired),
    synthesis(rpusd4, 0.05 * U / T, source="Balance unit granule-competent enzyme."),
    degradation(rpusd4, 0.05 / T, source="Borrow RPUSD3 lifetime."),
    Access(pool=bound16).named("fastkd2_rnr2_access"),
    synthesis(ngrn, 0.05 * U / T, source="Assume balanced mitochondrial NGRN delivery."),
    degradation(ngrn, 0.05 / T, source="Borrow FASTKD2 free lifetime."),
    large, nd6, GranuleAccess(factor=factor),
    synthesis(factor, 0.05 * U / T, source="Balance unit RNA-free FASTKD2 delivery."),
    degradation(factor, 0.05 / T, source="Borrow FASTK mean free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    ptcd1: 1 * U, protected: 0 * U, rpusd4: 1 * U, before: 0 * U, retired: 0 * U,
    ngrn: 1 * U, early_loss: 0 * U, factor: 1 * U, pre16: 0 * U, pre6: 0 * U, bound16: 0 * U, bound6: 0 * U,
}
# Vary NGRN at equal 16S and ND6. Count early losses separately
# from post-FASTKD2 retirement. Both exits return one FASTKD2.


from runs.protein_lifetimes import lifetime as measured_lifetime

life_fastkd2 = measured_lifetime("FASTKD2", factor)
parts = life_fastkd2.renew(parts)
start.update(life_fastkd2.start)
