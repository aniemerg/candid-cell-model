"""O75306. NDUFS2 belongs to the matrix-facing quinone module.
PMID 22036843 apparent Km 10.2 micromolar decylubiquinone and 55
micromolar ubiquinone-1 describe complex assays with distinct analogs.
Neither calibrates free NDUFS2 nor endogenous Q10. Leave NADH oxidation
to l10_complex_i. PMC3829151 supports NDUFAF7-dependent symmetric
dimethylation of mature Arg85 and early complex I stabilization.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_trmt61b import nd1_protein
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NDUFS2Completion(Component):
    source = (
        "Count an early module containing one unmarked NDUFS2. Lump "
        "two methyl transfers at unit half saturation of SAM and one "
        "completion/T per unit precursor and enzyme. Assume one ND1 "
        "per stabilized module and one complementary set. The route "
        "joins existing ND3/ND6 accounting after a unit-input 1 T wait "
        "and NDUFA9 closure of the junction in l03_ndufa9. "
        "This order is hypothetical, with no specific direct bond implied."
    )
    enzyme: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    nd1: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * module * donor / (1 * U + donor),
        per_cycle=[spend(1, module), spend(2, donor), form(1, marked), form(2, spent)],
        publish_extent=True,
    )
    join = cycle(
        rate=joining * marked * nd1 * rest,
        per_cycle=[spend(1, marked), spend(1, nd1), spend(1, rest), form(1, product)],
        publish_extent=True,
    )


enzyme, module, marked, rest, loose = (
    cell.stock(matrix, name, U) for name in (
        "active_ndufaf7", "q_module_ndufs2", "q_module_ndufs2_sdma85",
        "complex_i_sets_awaiting_q_nd1_nd3_nd6", "complex_i_q_joined_sets_before_ndufa9",
    )
)
route = NDUFS2Completion(enzyme=enzyme, module=module, donor=sam, spent=sah,
                         marked=marked, nd1=nd1_protein, rest=rest, product=loose)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced matrix delivery."),
    degradation(enzyme, 0.05 / T, source="Borrow TRMT61B mean life 20 T."),
    # The unaided join here and the TIMMDC1-held join in l02_timmdc1_nd1
    # both draw on the marked module and the complementary sets.
    Access(pool=marked).named("q_module_sdma85_access"),
    Access(pool=rest).named("complex_i_awaiting_sets_access"),
)
# With ND1 translation enabled vary SAM. Each joined set removes
# one ND1. Marked + cumulative joining, less junctions that part in
# l03_ndufa9, counts half the SAH made here.
start: dict[Stock, Quantity] = {enzyme: 1 * U, module: 0 * U, marked: 0 * U, rest: 0 * U, loose: 0 * U}


# NDUFAF7 (UniProt Q7L592, RHEA:48108) supplies the matrix pool read by NDUFS2Completion.
# Import the chain before a separate matrix maturation step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NDUFAF7", enzyme, route="matrix_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
