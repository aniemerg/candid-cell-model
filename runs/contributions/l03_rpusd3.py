"""R-HSA-9937369. Human cells, PMC5210091 Figs 2 and EV2.

RPUSD3 loss lowers COXI and COXIII synthesis without equivalent loss
of message. Represent effective RPUSD3 activity with a smaller TRUB2 term,
leaving direct assignment of catalysis to TRUB2 open. No obligate
heterodimer stoichiometry inferred. Follow an extra RNA cohort before
entry into the long-tail template pools. Assume these enter without
m1A and with full translation efficiency after isomerization. Allow
partial translation beforehand. Other messages retain their own paths.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l03_trmt61b as mt
from runs.contributions.l03_mrps10 import small, material
from runs.contributions.l06_mterf4 import mature_large
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation, synthesis


class CoxIsomerization(Component):
    source = (
        "Assume equivalent binding weights and competition for one "
        "writer with 1 U half-saturation and 1/T maximal turnover. "
        "Borrow half of TemplateOutput activity before modification "
        "as a sensitivity assumption. No added nucleotide or SAM."
    )
    # O95900 RHEA:56644 PMIDs 27974379, 31477916. Apportion
    # 10% of unit-input activity to TRUB2 as a sensitivity case.
    # Preserve unit aggregate turnover and allow residual RPUSD3
    # activity without TRUB2. Both read the same unmarked cohort.
    support: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    minor = parameter(0.1 / T, nonnegative=True)
    turnover = parameter(0.9 / T, nonnegative=True)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    isomerize = flow(source=bare, target=ready, rate=(turnover * writer + minor * support)
                     * bare / (1 * U + bare + other),
                     publish_total=True)
    early = cycle(rate=activity * bare * ssu * lsu * material,
                  per_cycle=[spend(1, material), form(1, protein)], publish_extent=True)


trub2 = cell.stock(matrix, "active_trub2", U)
writer = cell.stock(matrix, "active_rpusd3", U)
one = cell.stock(matrix, "mt_co1_before_psi", U)
three = cell.stock(matrix, "mt_co3_before_psi", U)
co1 = CoxIsomerization(support=trub2, writer=writer, bare=one, other=three, ready=mt.co1, ssu=small,
                       lsu=mature_large, material=material, protein=mt.protein).named("psi_co1")
co3 = CoxIsomerization(support=trub2, writer=writer, bare=three, other=one, ready=mt.co3[0], ssu=small,
                       lsu=mature_large, material=material, protein=mt.protein4).named("psi_co3")
# RPUSD3 (UniProt Q6P087, RHEA:56644) supplies the matrix pool read by CoxIsomerization.
# Import the chain before a separate matrix maturation step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "RPUSD3", writer, 0.05 * U / T,
    source='Balance 1 U granule-competent activity.',
    route="matrix_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    co1, co3,
    synthesis(trub2, 0.05 * U / T, source="Balance 1 U active TRUB2."),
    degradation(trub2, 0.05 / T, source="Assume same 20 T lifetime as RPUSD3."),
    *expression_birth.parts,
    degradation(writer, 0.05 / T, source="Borrow FASTKD2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {writer: 1 * U, trub2: 1 * U, one: 0 * U, three: 0 * U}
start.update(expression_birth.start)
