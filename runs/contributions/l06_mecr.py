"""Follow the OXSM C8 cohort beyond CBR4 without releasing the carrier.

Vary MECR turnover and follow enoyl-ACP, matrix NADPH and competing
CBR4 reduction. Sum all C8-loaded carrier states, including keto and
hydroxy. Each of the two reductions costs one matrix NADPH. Stop before
lipoate transfer, with no mixing into the ETF octanoyl-CoA pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.bridge_supply import assemble_supply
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


# Human HTD2, UniProtKB 2026_04 P86397. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB P86397, RHEA:13097, PDB 3IR3 biological assembly 1 assigned by the authors.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
htd2_assembly, expression_birth = assemble_supply(
    parts, "HTD2", htd2, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="HTD2 precursor loss is illustrative. PDB 3IR3 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)


# Human MECR, UniProtKB 2026_04 Q9BV79. Combine matrix entry and maturation into one
# effective transit.
# UniProtKB Q9BV79, RHEA:22564, reviewed subunit annotation, PMID 12654921, PMID 18479707.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
mecr_assembly, expression_birth_mecr = assemble_supply(
    parts, "MECR", mecr, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="MECR precursor loss is illustrative. UniProtKB Q9BV79 supports the assembly.",
)
parts = expression_birth_mecr.parts
start.update(expression_birth_mecr.start)
