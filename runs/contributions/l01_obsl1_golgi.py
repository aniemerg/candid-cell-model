"""O75147 and Q8N3Y1. OBSL1 recruits a shared CUL7-FBXW8 to Golgi.

PMID 21572988 links OBSL1 to Golgi targeting of the ligase and
GRASP65 ubiquitination in rodent neurons. Transfer to an optional
human neuronal cohort with a cytosol-facing Golgi client. Treat
uncommitted membrane-accessible OBSL1 as redistributable between
this site and CCDC8. Resolve intact GRASP65 (GORASP1) separately
from GRASP55. No Golgi size or dendritic morphology prediction.

At matched OBSL1 vary CCDC8 priming and compare GRASP65 turnover
with LL5beta and IRS1 tagging. Local and occupied retain one OBSL1
and one ligase. Occupied, tagged, busy and products each retain a
GRASP65 equivalent. One charged donor package per committed client.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_obsl1 import MembraneAssembly, adapter, ligase, donor, Recognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiRecognition(Recognition):
    source = (
        "Borrow IRS1 capture and transfer in 1 T at unit partners "
        "and 2 T escape. Assume release from the Golgi on tagging, "
        "with no deubiquitination before proteasome delivery."
    )


local, client, occupied, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "golgi_obsl1_cul7_fbxw8", "golgi_accessible_gorasp1", "golgi_obsl1_cul7_gorasp1",
        "tagged_gorasp1", "proteasome_gorasp1", "gorasp1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    MembraneAssembly(site=adapter, partner=ligase, assembled=local).named("golgi_obsl1_cul7"),
    GolgiRecognition(free=local, client=client, complexed=occupied, donor=donor, tagged=tagged),
    Access(pool=adapter).named("obsl1_membrane_choice"),
    Access(pool=local).named("obsl1_golgi_access"),
    Access(pool=occupied).named("obsl1_gorasp1_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_gorasp1"),
    Process(bound=busy, free=free, products=products).named("process_gorasp1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
