"""Optional mitotic cohort after nuclear envelope breakdown.

R03 Q9UJT9 GO:0005813 (ISS 748054), GO:0019005. PMID 22306998
reports mitosis-specific Aurora A interaction, centrosomal colocalization
and turnover in transformed epithelial models. Borrow that context only.
No interphase client pulse or effect on spindle function is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_kdm2a import core
from runs.contributions.l09_spop import Tagging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitoticAssembly(Component):
    source = (
        "Q9UJT9. During this synthetic mitotic pulse the former nuclear "
        "SCF reserve is accessible to cytosolic receptors. Return released "
        "cores to the same reserve. Borrow l09_kdm2a 1 T capture at 1 U "
        "and 2 T residence, without modeling nuclear transport."
    )
    reserve: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(
        rate=binding * reserve * receptor,
        per_cycle=[spend(1, reserve), spend(1, receptor), form(1, active)],
        publish_extent=True,
    )
    release = cycle(
        rate=exchange * active,
        per_cycle=[spend(1, active), form(1, reserve), form(1, receptor)],
    )


receptor = cell.stock(cytosol, "mitotic_fbxl7", U)
active = cell.stock(cytosol, "mitotic_scf_fbxl7", U)
client = cell.stock(cytosol, "mitotic_aurka", U)
tagged = cell.stock(cytosol, "tagged_aurka", U)
occupied = cell.stock(cytosol, "proteasome_aurka", U)
products = cell.stock(cytosol, "aurka_peptide_equivalents", U)
assembly = MitoticAssembly(reserve=core, receptor=receptor, active=active)
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_aurka")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_aurka")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_aurka")
parts: tuple[Component, ...] = (
    assembly, tagging, delivery, processing,
    synthesis(receptor, 0 * U / T, source="Optional FBXL7 pulse with no further synthesis."),
    degradation(active, 0.1 / T, source="Borrow l09_kdm2a 10 T assembled lifetime."),
    p.Access(pool=active).named("fbxl7_access"),
)
# Add available FBXL7 and eligible Aurora A together for the mitotic comparison.
# The intact cohort excludes tagged subunits. Full material also counts products.
start: dict[Stock, Quantity] = {
    receptor: 0 * U, active: 0 * U, client: 0 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}
