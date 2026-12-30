"""At fixed KARS1 and complementary material, vary AIMP2 and follow
MSC-associated tRNA-Lys charging and ERK-dependent dimer departure.
Scaffold, occupied and phosphorylated states each retain one AIMP2 and
one partner set. Only the latter two hold a KARS1 dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_kars_mitf import scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ScaffoldSupply(Component):
    source = (
        "CPX-2469 (inferred), PMID 32644155 and R-HSA-379688. "
        "Complement counts one EEF1E1, EPRS1, DARS1, IARS1, QARS1, "
        "RARS1, MARS1, AIMP1 and LARS1 as a matched allotment, without "
        "asserting a stable intermediate. Hold this additional cohort "
        "apart from already tracked active synthetases. One AIMP2 "
        "completes a KARS1 docking seat. l05_kars_mitf recruits two "
        "KARS1 chains and owns both lysine charging reactions. Assume "
        "stable scaffold and unit-input 1 T assembly as for KARS1 capture."
    )
    protein: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * protein * partners,
                     per_cycle=[move(1, partners, site), spend(1, protein)], publish_extent=True)


free = cell.stock(cytosol, "free_aimp2", U)
partners = cell.stock(cytosol, "msc_sets_without_aimp2_kars1", U)
parts: tuple[Component, ...] = (
    ScaffoldSupply(protein=free, partners=partners, site=scaffold),
    Access(pool=free).named("aimp2_access"),
    synthesis(free, 0 * U / T, source="Optional extra AIMP2 supply."),
    degradation(free, 0.05 / T, source="Borrow KARS1 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, partners: 0 * U}


# AIMP2 (UniProt Q13155) supplies the cytosol pool read by ScaffoldSupply.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_aimp2 = measured_lifetime("AIMP2", free)
parts = life_aimp2.renew(parts)
start.update(life_aimp2.start)
expression_birth = expression_sources.replace_supply(
    parts, "AIMP2", life_aimp2.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
