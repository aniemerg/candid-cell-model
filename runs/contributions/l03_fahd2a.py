"""Human FAHD2A, Q96GK7 RHEA:16021 in the repair direction.

PMID 38287013 Table 1 recombinant human proteins. FAHD2A Km 22.2
micromolar and Vmax 22.2 micromol/min/mg happen to coincide numerically.
Use the Km at the FAHD2B scale of 100 micromolar/U. Compare kcat
13.6 vs 68.7 per second by ratio only. Equal U denotes equal active
site amounts. Ignore reverse flux and decarboxylation over the pulse.
Keto substrate becomes available to MDH2 and citrate synthase.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_fahd2b import conversion, enol
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AlternateRepair(Component):
    source = (
        "Scale the FAHD2B reference turnover by measured kcat ratio. "
        "Share withdrawal up to 2/T, above combined initial dilute "
        "hazards at unit active abundances. Each flow preserves one C4."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    midpoint = parameter(0.222 * U, within=(0.001, 1000))
    relative = parameter(13.6 / 68.7, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    repair = flow(
        source=substrate, target=product,
        rate=conversion.turnover * relative * enzyme * substrate / (midpoint + substrate),
        publish_total=True,
    )


active = cell.stock(matrix, "active_fahd2a", U)
route = AlternateRepair(enzyme=active, substrate=enol, product=oxaloacetate)
# Newly supplied FAHD2A must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_fahd2a
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as fahd2a_location
from runs.nuclear_inventory import cell as fahd2a_inventory
from runs.contributions.l09_turnover import Access as fahd2a_access
fahd2a_unloaded = fahd2a_inventory.stock(fahd2a_location, "fahd2a_unloaded", U)
fahd2a_retirement = 0.05 / T

# FAHD2A (UniProt Q96GK7, RHEA:16021) supplies the matrix pool read by AlternateRepair.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "FAHD2A", fahd2a_unloaded, 0.05 * U / T,
    source='Assume import balancing 1 U active sites.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(fahd2a_unloaded, fahd2a_retirement, source="Match FAHD2B 20 T lifetime without mapping hepatocyte hours."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
start[fahd2a_unloaded] = 0 * U
parts = (*parts,
    fahd2a_access(pool=fahd2a_unloaded).named("bl_fahd2a_unloaded_access"),
    fahd2a_access(pool=active).named("bl_fahd2a_competent_access"),
)
