"""At fixed matrix dGuo, vary dAdo and follow dGMP and adenine exchange.

Count each nucleoside plus its monophosphate, and one ATP converted
to ADP per event. No import, downstream phosphorylation or DNA synthesis.
"""

from runs.oligomerization import homomer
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
# DGUOK forms a 2-chain enzyme. Mature DGUOK counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
dguok_assembly = homomer(
    "DGUOK", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q16854 (DGUOK), RHEA:19201. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    salvage,
    synthesis(dguok_assembly.chain, 0.025 * U / T, source="Assumed production and import at starting balance."),
    degradation(active, 0.1 / T, source="Assume replacement tenfold slower than catalytic cycling."),
)
# Synthetic active sites and no nucleoside pulse until supplied.
start: dict[Stock, Quantity] = {active: 0.25 * U, guo: 0 * U, ado: 0 * U, dgmp: 0 * U, damp: 0 * U}


# DGUOK delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "DGUOK", dguok_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *dguok_assembly.parts)
start.update(dguok_assembly.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=damp).named("bl_l06_dguok_damp_access"),
)
