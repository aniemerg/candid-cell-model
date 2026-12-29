"""R-HSA-9932512 and R-HSA-9932859. Mammalian CRY2-FBXL3-SKP1
structures (doi:10.1038/nature11964) motivate selecting PER-free,
FAD-free substrate. Supply a phosphorylated nuclear pulse as in the
Reactome event. No assumption that phosphorylation is necessary for
all recognition or that AMPK targets CRY2 as it does CRY1.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_fbxl3 as fast, l09_fbxl21 as slow
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


client = cell.stock(nucleus, "exposed_phospho_cry2", U)
bound3 = cell.stock(nucleus, "scf_fbxl3_phospho_cry2", U)
bound21 = cell.stock(nucleus, "scf_fbxl21_phospho_cry2", U)
tagged = cell.stock(nucleus, "tagged_phospho_cry2", U)
occupied = cell.stock(nucleus, "proteasome_cry2", U)
products = cell.stock(nucleus, "cry2_peptide_equivalents", U)
# Assume equal conditional accessibility to CRY1. Borrow 1 and 0.25
# per U donor per T for the two ligases. Both release ligase immediately
# after transfer and feed the same terminal tagged cohort.
parts: tuple[Component, ...] = (
    fast.CryRecognition(ligase=fast.active, client=client, bound=bound3,
                        package=nuclear_donor, tagged=tagged).named("fbxl3_cry2"),
    slow.WeakTagging(ligase=slow.active, client=client, bound=bound21,
                     package=nuclear_donor, tagged=tagged).named("fbxl21_cry2"),
    Access(pool=client).named("primed_cry2_access"),
    Access(pool=bound3).named("fbxl3_cry2_access"),
    Access(pool=bound21).named("fbxl21_cry2_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_cry2"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_cry2"),
)
start: dict[Stock, Quantity] = {
    client: 0 * U, bound3: 0 * U, bound21: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
