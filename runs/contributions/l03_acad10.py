"""Q6JQN1 RHEA:86871 PMID 39174697. Human ACAD10 couples kinase
and elimination activities on C6 thioesters. doi:10.1038/s41594-025-01596-4
Fig 1e supports utilization of free phosphorylated intermediate.
Assign 2-hexenoyl-CoA to the beta-oxidation competent trans pool.
Elimination releases phosphate without net ETF reduction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_acads import enoyl
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyAcylEntry(Component):
    source = (
        "Assume independently accessible domains on each competent "
        "ACAD10. Match unit-input 1 T waits to the C6 oxidation scale. "
        "Retain FAD internally and buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    elimination = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=phosphorylation * enzyme * substrate * atp,
                     per_cycle=[move(1, substrate, intermediate), move(1, atp, adp)],
                     publish_extent=True)
    eliminate = cycle(rate=elimination * enzyme * intermediate,
                      per_cycle=[move(1, intermediate, product), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_acad10", U)
substrate = cell.stock(matrix, "hydroxyhexanoyl_coa_4", U)
intermediate = cell.stock(matrix, "phosphohexanoyl_coa_4", U)
# Newly supplied ACAD10 must acquire FAD before catalysis.
# The initial competent amount already includes its ligand. bl_cof_acad10
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as acad10_location
from runs.nuclear_inventory import cell as acad10_inventory
from runs.contributions.l09_turnover import Access as acad10_access
acad10_unloaded = acad10_inventory.stock(acad10_location, "acad10_unloaded", U)
acad10_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    HydroxyAcylEntry(enzyme=active, substrate=substrate, intermediate=intermediate,
                     product=enoyl, atp=atp_m, adp=adp_m, pi=phosphate),
    synthesis(acad10_unloaded, 0.1 * U / T, source="Balance unit active import."),
    degradation(acad10_unloaded, acad10_retirement, source="Borrow ACADS mean lifetime of 10 T."),
)
# Follow a 4-hydroxy pulse to ECHS1 and butyryl-CoA. ATP spent
# equals residual intermediate plus cumulative C6 enoyl delivery.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, intermediate: 0 * U}


# ACAD10 (UniProt Q6JQN1, RHEA:86871) supplies the matrix pool read by HydroxyAcylEntry.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ACAD10", acad10_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[acad10_unloaded] = 0 * U
parts = (*parts,
    acad10_access(pool=acad10_unloaded).named("bl_acad10_unloaded_access"),
    acad10_access(pool=active).named("bl_acad10_competent_access"),
)
