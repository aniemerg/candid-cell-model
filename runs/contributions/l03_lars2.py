"""First loading of the existing mitochondrial tRNA Leu(UUR) cohort.

Reactome R-HSA-6787525. PMID 23097428 demonstrates the A58 reaction
and suggests T-loop stabilization. Its effect on LARS2 is unresolved.
Allow both forms to charge, so early capture can also limit SAM use
and free TRMT61B for 16S or matrix messages. The four tRNA pools sum
to input. Total charged RNA counts leucine consumption and AMP release.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l03_m1g9 import IleCharging
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l03_trmt61b import marked, trna
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeuCharging(IleCharging):
    source = (
        "UniProt Q15031 LARS2, EC 6.1.1.4. Borrow IleCharging activation "
        "stoichiometry and 0.1/T hazard at unit pools. Use its twofold "
        "difference only as a sensitivity case for less folded unmarked "
        "RNA. Equal early and late coefficients remove that assumption."
    )


active, amino, first, second = (
    cell.stock(matrix, name, U) for name in (
        "active_lars2", "leucine", "leu_uur_charged_before_m1a58", "leu_uur_charged_m1a58",
    )
)
charging = LeuCharging(enzyme=active, amino=amino, bare=trna, marked=marked,
                       loaded_bare=first, loaded_marked=second, atp=atp_m, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    charging,
    synthesis(active, 0.05 * U / T, source="Balance unit imported LARS2 stock."),
    degradation(active, 0.05 / T, source="Borrow IARS2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, amino: 0 * U, first: 0 * U, second: 0 * U}


# LARS2 (UniProt Q15031, RHEA:11688) supplies the matrix pool read by LeuCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_lars2 = measured_lifetime("LARS2", active)
parts = life_lars2.renew(parts)
start.update(life_lars2.start)
expression_birth = expression_sources.replace_supply(
    parts, "LARS2", life_lars2.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
