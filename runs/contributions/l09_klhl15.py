"""Optional neuronal client pulse for the cytosolic 2:2:2 assembly.

R03 CPX-8097 inferred roster. PMID 33199366 supports recognition
of doublecortin and DCLK1 through their tandem DCX domains. Count only
accessible molecules. Neither client stands in for the other and both
draw on the finite charged donor and proteasome stocks.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


adaptor = cell.stock(cytosol, "klhl15_dimer", U)
active = cell.stock(cytosol, "active_crl3_klhl15", U)
assembly = Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl15")
# Borrow SPOP assembly and tagging scales with no preference. Use a
# finite preformed adaptor pulse to vary demand without a second core source.
parts: tuple[Component, ...] = (
    assembly,
    synthesis(adaptor, 0 * U / T, source="Additional dimer supply off outside the neuronal pulse."),
    degradation(active, 0.1 / T, source="Assume whole-complex loss as in KLHL5."),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, active: 0 * U}
# Each input is conserved across accessible, tagged, busy and peptide
# equivalents. Sum both busy stocks in the cytosolic capacity balance.
for name in ("dcx", "dclk1"):
    client = cell.stock(cytosol, "eligible_" + name, U)
    tagged = cell.stock(cytosol, "tagged_" + name, U)
    busy = cell.stock(cytosol, "proteasome_" + name, U)
    products = cell.stock(cytosol, name + "_peptide_equivalents", U)
    start.update({client: 0 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U})
    parts += (
        Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_" + name),
        Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_" + name),
        Process(bound=busy, free=free, products=products).named("process_" + name),
    )
