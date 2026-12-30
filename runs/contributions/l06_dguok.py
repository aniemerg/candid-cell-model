"""At fixed matrix dGuo, vary dAdo and follow dGMP and adenine exchange.

Count each nucleoside plus its monophosphate, and one ATP converted
to ADP per event. No import, downstream phosphorylation or DNA synthesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineSalvage(Component):
    source = (
        "Q16854 rows 452719 (IEA) and 452731 (IDA), RHEA:23452 and "
        "19201. Human DGUOK UniProt Q16854 and PMID 8706825 support "
        "preferential dGuo salvage. Borrow only the ordering. Assume "
        "a twofold affinity advantage with equal turnover, dAdo half "
        "saturation 1 U alone, and independent ATP saturation at 1 U. "
        "Shared denominator limits total turnover to one catalytic budget. "
        "Matrix ATP allocation is owned by l10_propionyl."
    )
    sites: Stock = reads_amount(U)
    guo: Stock = reads_amount(U)
    ado: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    preference = parameter(2, nonnegative=True)
    guanylate = cycle(
        rate=turnover * sites * atp / (atp + 1 * U)
        * preference * guo / (1 * U + preference * guo + ado),
        per_cycle=[move(1, guo, gmp), move(1, atp, adp)], publish_extent=True,
    )
    adenylate = cycle(
        rate=turnover * sites * atp / (atp + 1 * U) * ado / (1 * U + preference * guo + ado),
        per_cycle=[move(1, ado, amp), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(matrix, "active_dguok", U)
guo = cell.stock(matrix, "deoxyguanosine", U)
ado = cell.stock(matrix, "deoxyadenosine", U)
dgmp = cell.stock(matrix, "dgmp", U)
damp = cell.stock(matrix, "damp", U)
salvage = PurineSalvage(sites=active, guo=guo, ado=ado, gmp=dgmp, amp=damp, atp=atp_m, adp=adp_m)
parts: tuple[Component, ...] = (
    salvage,
    synthesis(active, 0.025 * U / T, source="Assumed production and import at starting balance."),
    degradation(active, 0.1 / T, source="Assume replacement tenfold slower than catalytic cycling."),
)
# Synthetic active sites and no nucleoside pulse until supplied.
start: dict[Stock, Quantity] = {active: 0.25 * U, guo: 0 * U, ado: 0 * U, dgmp: 0 * U, damp: 0 * U}


# DGUOK (UniProt Q16854, RHEA:19201) supplies the matrix pool read by PurineSalvage.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DGUOK", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
