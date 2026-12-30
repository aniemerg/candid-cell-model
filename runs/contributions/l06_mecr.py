"""Follow the OXSM C8 cohort beyond CBR4 without releasing the carrier.

Vary MECR turnover and follow enoyl-ACP, matrix NADPH and competing
CBR4 reduction. Sum all C8-loaded carrier states, including keto and
hydroxy. Each of the two reductions costs one matrix NADPH. Stop before
lipoate transfer, with no mixing into the ETF octanoyl-CoA pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_cbr4 import hydroxy
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnoylReduction(Component):
    source = (
        "Human mitochondrial HTD2 UniProt P86397, then Q9BV79 row "
        "654970 (IDA) and 654980 (TAS), RHEA:22564 reverse. Select ACP "
        "over the alternative CoA thioesters accepted in vitro. Assume "
        "buffered water and H+, early net forward dehydration and reduction "
        "and low substrate occupancy. Match CBR4 unit-input 1/T scale."
    )
    dehydratase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    dehydration = parameter(1 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    dehydrate = flow(source=substrate, target=intermediate,
                     rate=dehydration * dehydratase * substrate, publish_total=True)
    reduce = cycle(
        rate=reduction * reductase * intermediate * donor,
        per_cycle=[move(1, intermediate, product), move(1, donor, spent)], publish_extent=True,
    )


htd2 = cell.stock(matrix, "active_htd2", U)
mecr = cell.stock(matrix, "active_mecr", U)
enoyl = cell.stock(matrix, "trans_2_octenoyl_acp", U)
octanoyl = cell.stock(matrix, "octanoyl_acp", U)
reaction = EnoylReduction(dehydratase=htd2, reductase=mecr, substrate=hydroxy,
                          intermediate=enoyl, product=octanoyl, donor=nadph, spent=nadp).named("mecr_enoylreduction")
parts: tuple[Component, ...] = (
    reaction,
    # LIPT2 transfer in l03_lipt2 and the C8 condensation round of
    # l03_oxsm_c8 both draw on octanoyl-ACP.
    Access(pool=octanoyl).named("matrix_octanoyl_acp_access"),
    *(
    part for enzyme in (htd2, mecr) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Effective synthesis and matrix import."),
        degradation(enzyme, 0.05 / T, source="Borrow the CBR4 synthetic 20 T lifetime."),
    )
))
start: dict[Stock, Quantity] = {htd2: 1 * U, mecr: 1 * U, enoyl: 0 * U, octanoyl: 0 * U}


# HTD2 (UniProt P86397, RHEA:13097) supplies the matrix pool read by EnoylReduction.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HTD2", htd2, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
