"""Q6P2I3 rows 489175 and 489177 (IDA). PMID 38287013 Table 1
recombinant human FAHD2B coupled enol-to-keto assay gave Km 296 ± 12
micromolar and kcat 68.7 ± 3.3 /second. Use the Km with the 100
micromolar/U convention of FAHD1. No mapping from seconds to T.
Approximate the initial repair of an enol pulse under keto consumption.
Exclude spontaneous exchange, reverse flux and minor decarboxylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxaloacetateRepair(Component):
    source = (
        "Q6P2I3. Assume 1/T saturated turnover to give about 0.25/T "
        "fractional conversion at unit enzyme and substrate within 4 T. "
        "Release one intact C4 molecule per enol consumed."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(2.96 * U, within=(0.001, 1000))
    repair = flow(source=substrate, target=product,
                  rate=turnover * enzyme * substrate / (km + substrate), publish_total=True)


active = cell.stock(matrix, "active_fahd2b", U)
enol = cell.stock(matrix, "enol_oxaloacetate", U)
conversion = OxaloacetateRepair(enzyme=active, substrate=enol, product=oxaloacetate)
# Newly supplied FAHD2B must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_fahd2b
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as fahd2b_location
from runs.nuclear_inventory import cell as fahd2b_inventory
from runs.contributions.l09_turnover import Access as fahd2b_access
fahd2b_unloaded = fahd2b_inventory.stock(fahd2b_location, "fahd2b_unloaded", U)
fahd2b_retirement = 0.05 / T

supply = synthesis(fahd2b_unloaded, 0.05 * U / T, source="Assume balanced delivery of active enzyme.")
loss = degradation(fahd2b_unloaded, fahd2b_retirement, source="Borrow FAHD1 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (conversion, supply, loss)
# Move part of the initial keto stock here to compare at fixed C4 supply.
start: dict[Stock, Quantity] = {active: 1 * U, enol: 0 * U}


# FAHD2B (UniProt Q6P2I3, RHEA:16021) supplies the matrix pool read by OxaloacetateRepair.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "FAHD2B", fahd2b_unloaded, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
start[fahd2b_unloaded] = 0 * U
parts = (*parts,
    fahd2b_access(pool=fahd2b_unloaded).named("bl_fahd2b_unloaded_access"),
    fahd2b_access(pool=active).named("bl_fahd2b_competent_access"),
)
