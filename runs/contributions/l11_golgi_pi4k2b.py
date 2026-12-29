"""At fixed soluble PI4K2B pulse compare PI4P for OSBP exchange
and surface phosphorylation across Rac1 inputs. Count kinase in all
three states. Each additional Golgi PI4P costs one PI and one ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l11_pi4k2b import free, atp_c, adp_c
from runs.contributions.l10_pi4k2a import ResidentPiKinase, golgi_pi, pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiPartition(Component):
    source = (
        "R-HSA-1676185 selects PI4K2B as one possible Golgi kinase. "
        "PMID 12324459 active microsomal fraction and PMC3475384 "
        "soluble monomer versus clathrin-associated molecules support "
        "partitioning, without assigning all membrane activity to Golgi. "
        "Assume 0.1/T Golgi capture and the surface 2 T residence, "
        "protection until return to existing soluble turnover. Borrow "
        "resident alpha transfer law for the membrane-active beta form. "
        "No isoform ratio inferred from whole-cell copy estimates."
    )
    soluble: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    arrival = parameter(0.1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = flow(source=soluble, target=recruited, rate=arrival * soluble)
    leave = flow(source=recruited, target=soluble, rate=release * recruited)


active = cell.stock(cytosol, "golgi_active_pi4k2b", U)
parts: tuple[Component, ...] = (
    GolgiPartition(soluble=free, recruited=active),
    ResidentPiKinase(enzyme=active, lipid=golgi_pi, marked=pip,
                     atp=atp_c, adp=adp_c).named("golgi_pi4k2b_transfer"),
)
start: dict[Stock, Quantity] = {active: 0 * U}
